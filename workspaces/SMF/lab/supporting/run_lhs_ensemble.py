#!/usr/bin/env python3
"""Prepare, run, and score a reproducible tRIBS Latin-hypercube ensemble."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import qmc


SEED = 20261126
N_SAMPLES = 100
LAB_DIR = Path(__file__).resolve().parents[1]
ENSEMBLE_DATA_DIR = LAB_DIR / "supporting" / "data" / "ensemble"
PARAMETER_FILE = ENSEMBLE_DATA_DIR / "tRIBS_Parameters.csv"
BASE_INPUT = LAB_DIR / "SMF.in"
BASE_SOIL = LAB_DIR / "data" / "model" / "soil" / "soils.sdt"
OBSERVATIONS = LAB_DIR.parent / "init_data" / "met" / "SMF_Observations_1993-2025.xlsx"
EXPERIMENT_DIR = ENSEMBLE_DATA_DIR / f"lhs_{N_SAMPLES}_seed_{SEED}"
DESIGN_FILE = EXPERIMENT_DIR / "design.csv"
METADATA_FILE = EXPERIMENT_DIR / "parameter_metadata.csv"
RUNS_DIR = EXPERIMENT_DIR / "runs"

EVENTS = {
    "aug12": ("2014-08-12 16:00", "2014-08-12 22:00"),
    "sep08": ("2014-09-08 00:00", "2014-09-08 11:00"),
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_parameter_file(path: Path) -> list[dict]:
    """Parse the human-readable, sectioned parameter CSV."""
    lines = [line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines()]
    section_rows: dict[str, list[str]] = {}
    section = None
    global_rows: list[str] = []

    for line in lines:
        if not line:
            continue
        if line.startswith("#") and line.endswith("#"):
            section = line.strip("#").strip()
            section_rows[section] = []
            continue
        if line.lower().startswith("parameter,file/soil-or-land-class"):
            section = "global"
            global_rows = [line]
            continue
        if section == "global":
            global_rows.append(line)
        elif section is not None:
            section_rows[section].append(line)

    expected = {"Ks", "ThetaS_m3/m3 and n_m3/m3", "f_1/mm"}
    missing = expected.difference(section_rows)
    if missing:
        raise ValueError(f"Missing parameter sections: {sorted(missing)}")

    parameters: list[dict] = []
    soil_specs = [
        ("Ks", "Ks", ("Ks_mm/hr",)),
        ("ThetaS_m3/m3 and n_m3/m3", "ThetaS_n", ("ThetaS_m3/m3", "n_m3/m3")),
        ("f_1/mm", "f", ("f_1/mm",)),
    ]
    for section_name, short_name, columns in soil_specs:
        rows = list(csv.DictReader(section_rows[section_name]))
        if not rows:
            raise ValueError(f"No rows found in section {section_name}")
        for row in rows:
            soil_id = int(row["Soil_ID"])
            parameters.append(
                {
                    "name": f"{short_name}_soil_{soil_id}",
                    "target": "soil",
                    "soil_id": soil_id,
                    "soil_columns": "|".join(columns),
                    "input_key": "",
                    "minimum": float(row["Minimum"]),
                    "maximum": float(row["Maximum"]),
                    "distribution": row["distribution"].strip().lower(),
                    "units": row["units"].strip(),
                }
            )

    if not global_rows:
        raise ValueError("Missing global parameter table")
    for row in csv.DictReader(global_rows):
        parameters.append(
            {
                "name": row["parameter"].strip(),
                "target": "input",
                "soil_id": "",
                "soil_columns": "",
                "input_key": row["parameter"].strip(),
                "minimum": float(row["minimum"]),
                "maximum": float(row["maximum"]),
                "distribution": row["distribution"].strip().lower(),
                "units": row["units"].strip(),
            }
        )

    names = [item["name"] for item in parameters]
    if len(names) != len(set(names)):
        raise ValueError("Parameter names must be unique")
    for item in parameters:
        low, high = item["minimum"], item["maximum"]
        if not math.isfinite(low) or not math.isfinite(high) or low >= high:
            raise ValueError(f"Invalid bounds for {item['name']}: {low}, {high}")
        if item["distribution"] not in {"uniform", "log-uniform", "loguniform"}:
            raise ValueError(f"Unsupported distribution for {item['name']}: {item['distribution']}")
        if item["distribution"].startswith("log") and low <= 0:
            raise ValueError(f"Log-uniform bounds must be positive for {item['name']}")
    return parameters


def replace_input_values(text: str, replacements: dict[str, object]) -> str:
    lines = text.splitlines()
    counts = {key: 0 for key in replacements}
    for index, line in enumerate(lines[:-1]):
        for key, value in replacements.items():
            if line.lstrip().startswith(f"{key}:"):
                lines[index + 1] = str(value)
                counts[key] += 1
    bad = {key: count for key, count in counts.items() if count != 1}
    if bad:
        raise ValueError(f"Input keys not found exactly once: {bad}")
    return "\n".join(lines) + "\n"


def generate_design(parameters: list[dict]) -> pd.DataFrame:
    sampler = qmc.LatinHypercube(d=len(parameters), scramble=True, seed=SEED)
    unit = sampler.random(n=N_SAMPLES)
    values = np.empty_like(unit)
    for column, parameter in enumerate(parameters):
        low, high = parameter["minimum"], parameter["maximum"]
        if parameter["distribution"].startswith("log"):
            values[:, column] = np.exp(np.log(low) + unit[:, column] * (np.log(high) - np.log(low)))
        else:
            values[:, column] = low + unit[:, column] * (high - low)
    design = pd.DataFrame(values, columns=[item["name"] for item in parameters])
    design.insert(0, "run_id", [f"run_{index:03d}" for index in range(1, N_SAMPLES + 1)])
    return design


def prepare() -> None:
    parameters = parse_parameter_file(PARAMETER_FILE)
    base_soil = pd.read_csv(BASE_SOIL)
    expected_soils = {int(item["soil_id"]) for item in parameters if item["target"] == "soil"}
    actual_soils = set(base_soil["ID"].astype(int))
    if not expected_soils.issubset(actual_soils):
        raise ValueError(f"Unknown soil IDs: {sorted(expected_soils - actual_soils)}")

    for item in parameters:
        if item["target"] == "soil":
            for column in item["soil_columns"].split("|"):
                if column not in base_soil.columns:
                    raise ValueError(f"Missing soil column {column}")
                # LHS values are continuous even when every baseline value in a
                # column happens to be an integer.
                base_soil[column] = base_soil[column].astype(float)

    EXPERIMENT_DIR.mkdir(parents=True, exist_ok=True)
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    if DESIGN_FILE.exists():
        design = pd.read_csv(DESIGN_FILE)
        expected_columns = ["run_id"] + [item["name"] for item in parameters]
        if list(design.columns) != expected_columns or len(design) != N_SAMPLES:
            raise ValueError(f"Existing design is incompatible: {DESIGN_FILE}")
    else:
        design = generate_design(parameters)
        design.to_csv(DESIGN_FILE, index=False, float_format="%.12g")
    pd.DataFrame(parameters).to_csv(METADATA_FILE, index=False)

    provenance = {
        "created_utc": utc_now(),
        "seed": SEED,
        "sample_count": N_SAMPLES,
        "dimension_count": len(parameters),
        "sampler": "scipy.stats.qmc.LatinHypercube(scramble=True)",
        "parameter_file": str(PARAMETER_FILE),
        "parameter_file_sha256": sha256(PARAMETER_FILE),
        "base_input": str(BASE_INPUT),
        "base_input_sha256": sha256(BASE_INPUT),
        "base_soil": str(BASE_SOIL),
        "base_soil_sha256": sha256(BASE_SOIL),
        "spatial_output_disabled_in_ensemble_copies": True,
        "node_pixel_diagnostics_disabled_in_ensemble_copies": True,
    }
    (EXPERIMENT_DIR / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    base_input_text = BASE_INPUT.read_text()
    for _, sample in design.iterrows():
        run_id = sample["run_id"]
        run_dir = RUNS_DIR / run_id
        output_dir = run_dir / "outputs"
        run_dir.mkdir(parents=True, exist_ok=True)
        output_dir.mkdir(parents=True, exist_ok=True)

        soil = base_soil.copy()
        replacements: dict[str, object] = {
            "SOILTABLENAME": str((run_dir / "soils.sdt").resolve()),
            "OUTFILENAME": str((output_dir / "SMF").resolve()),
            "OPTSPATIAL": 0,
            "NODEOUTPUTLIST": "",
        }
        for item in parameters:
            value = float(sample[item["name"]])
            if item["target"] == "soil":
                selector = soil["ID"].astype(int) == int(item["soil_id"])
                for column in item["soil_columns"].split("|"):
                    soil.loc[selector, column] = value
            else:
                replacements[item["input_key"]] = f"{value:.12g}"

        # Protect the basic soil-water relationship after sampling.
        if (soil["ThetaS_m3/m3"] <= soil["ThetaR_m3/m3"]).any():
            raise ValueError(f"ThetaS <= ThetaR in {run_id}")
        if not np.allclose(soil["ThetaS_m3/m3"], soil["n_m3/m3"]):
            raise ValueError(f"ThetaS and n are not coupled in {run_id}")

        soil.to_csv(run_dir / "soils.sdt", index=False, float_format="%.12g")
        (run_dir / "SMF.in").write_text(replace_input_values(base_input_text, replacements))
        sample.to_frame().T.to_csv(run_dir / "parameters.csv", index=False)

    print(f"Prepared {len(design)} runs with {len(parameters)} parameters in {EXPERIMENT_DIR}")


def read_runtime(input_path: Path) -> float:
    lines = input_path.read_text().splitlines()
    for index, line in enumerate(lines[:-1]):
        if line.lstrip().startswith("RUNTIME:"):
            return float(lines[index + 1].strip())
    raise ValueError(f"RUNTIME not found in {input_path}")


def validate_qout(qout: Path, expected_runtime: float) -> tuple[bool, int, float | None]:
    if not qout.exists() or qout.stat().st_size == 0:
        return False, 0, None
    try:
        frame = pd.read_csv(qout, usecols=[0])
        rows = len(frame)
        last_time = float(frame.iloc[-1, 0]) if rows else None
        complete = rows > 100 and last_time is not None and last_time >= expected_runtime - 0.1
        return complete, rows, last_time
    except Exception:
        return False, 0, None


def run_one(run_id: str, executable: str, timeout_seconds: int) -> dict:
    run_dir = RUNS_DIR / run_id
    input_path = run_dir / "SMF.in"
    qout = run_dir / "outputs" / "SMF_Outlet.qout"
    status_path = run_dir / "status.json"
    expected_runtime = read_runtime(input_path)
    complete, rows, last_time = validate_qout(qout, expected_runtime)
    if complete:
        status = {
            "run_id": run_id,
            "status": "complete",
            "return_code": 0,
            "elapsed_seconds": None,
            "qout_rows": rows,
            "qout_last_time_hr": last_time,
            "finished_utc": utc_now(),
            "resumed_existing_result": True,
        }
        status_path.write_text(json.dumps(status, indent=2) + "\n")
        return status

    started = time.monotonic()
    status = {"run_id": run_id, "status": "running", "started_utc": utc_now()}
    status_path.write_text(json.dumps(status, indent=2) + "\n")
    return_code = -1
    error = ""
    try:
        with (run_dir / "simulation.log").open("w") as log:
            completed = subprocess.run(
                [executable, str(input_path)],
                cwd=LAB_DIR,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout_seconds,
                check=False,
            )
            return_code = completed.returncode
    except subprocess.TimeoutExpired:
        error = f"timeout after {timeout_seconds} seconds"
        return_code = 124
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"

    elapsed = time.monotonic() - started
    complete, rows, last_time = validate_qout(qout, expected_runtime)
    status = {
        "run_id": run_id,
        "status": "complete" if return_code == 0 and complete else "failed",
        "return_code": return_code,
        "elapsed_seconds": round(elapsed, 3),
        "qout_rows": rows,
        "qout_last_time_hr": last_time,
        "finished_utc": utc_now(),
        "resumed_existing_result": False,
        "error": error,
    }
    status_path.write_text(json.dumps(status, indent=2) + "\n")
    return status


def collect_statuses() -> pd.DataFrame:
    statuses = []
    if RUNS_DIR.exists():
        for status_path in sorted(RUNS_DIR.glob("run_*/status.json")):
            statuses.append(json.loads(status_path.read_text()))
    frame = pd.DataFrame(statuses)
    if not frame.empty:
        frame = frame.sort_values("run_id")
    frame.to_csv(EXPERIMENT_DIR / "run_status.csv", index=False)
    return frame


def run_ensemble(workers: int, timeout_seconds: int, run_ids: list[str] | None) -> None:
    if not DESIGN_FILE.exists():
        prepare()
    design = pd.read_csv(DESIGN_FILE)
    selected = design["run_id"].tolist()
    if run_ids:
        unknown = sorted(set(run_ids).difference(selected))
        if unknown:
            raise ValueError(f"Unknown run IDs: {unknown}")
        selected = run_ids
    executable = shutil.which("tRIBS") or "/opt/tRIBS/build/tRIBS"
    if not Path(executable).exists():
        raise FileNotFoundError("tRIBS executable not found")

    print(f"Running {len(selected)} simulations with {workers} worker(s)", flush=True)
    completed_count = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(run_one, run_id, executable, timeout_seconds): run_id for run_id in selected
        }
        for future in as_completed(futures):
            status = future.result()
            completed_count += 1
            print(
                f"[{completed_count}/{len(selected)}] {status['run_id']} {status['status']} "
                f"elapsed={status.get('elapsed_seconds')}",
                flush=True,
            )
    frame = collect_statuses()
    counts = frame["status"].value_counts().to_dict() if not frame.empty else {}
    print(f"Status summary: {counts}", flush=True)


def load_observed() -> pd.Series:
    frame = pd.read_excel(OBSERVATIONS, sheet_name="Discharge", skiprows=6)
    index = pd.to_datetime(frame["Date"].astype(str) + " " + frame["Time"].astype(str))
    observed = pd.Series(pd.to_numeric(frame["cfs"], errors="coerce").to_numpy() * 0.0283168, index=index)
    return observed.dropna().sort_index().groupby(level=0).mean()


def aligned_event(qout: Path, observed: pd.Series, start: str, end: str) -> tuple[pd.Series, pd.Series]:
    frame = pd.read_csv(qout)
    time_column = frame.columns[0]
    flow_columns = [column for column in frame.columns if "qstrm" in column.lower()]
    if not flow_columns:
        raise ValueError(f"No streamflow column in {qout}")
    index = pd.Timestamp("2014-07-01 00:00") + pd.to_timedelta(frame[time_column], unit="h")
    simulated = pd.Series(pd.to_numeric(frame[flow_columns[0]], errors="coerce").to_numpy(), index=index)
    simulated = simulated.dropna().sort_index().groupby(level=0).mean()
    grid = pd.date_range(start, end, freq="225s")

    def interpolate_to_grid(series: pd.Series) -> pd.Series:
        combined = series.reindex(series.index.union(grid)).sort_index().interpolate(method="time")
        return combined.reindex(grid)

    obs = interpolate_to_grid(observed)
    sim = interpolate_to_grid(simulated)
    valid = obs.notna() & sim.notna()
    return obs[valid], sim[valid]


def event_metrics(obs: pd.Series, sim: pd.Series) -> dict[str, float]:
    if len(obs) < 3:
        raise ValueError("Insufficient aligned observations")
    obs_values = obs.to_numpy(dtype=float)
    sim_values = sim.to_numpy(dtype=float)
    residual = sim_values - obs_values
    denominator = np.sum((obs_values - np.mean(obs_values)) ** 2)
    nse = 1.0 - np.sum(residual**2) / denominator if denominator else np.nan
    correlation = np.corrcoef(obs_values, sim_values)[0, 1]
    alpha = np.std(sim_values, ddof=1) / np.std(obs_values, ddof=1)
    beta = np.mean(sim_values) / np.mean(obs_values)
    kge = 1.0 - np.sqrt((correlation - 1) ** 2 + (alpha - 1) ** 2 + (beta - 1) ** 2)
    obs_peak_time = obs.idxmax()
    sim_peak_time = sim.idxmax()
    obs_volume = float(np.trapezoid(obs_values, dx=225.0))
    sim_volume = float(np.trapezoid(sim_values, dx=225.0))
    return {
        "n_points": len(obs),
        "NSE": float(nse),
        "KGE": float(kge),
        "RMSE_m3s": float(np.sqrt(np.mean(residual**2))),
        "PBIAS_pct": float(100.0 * np.sum(residual) / np.sum(obs_values)),
        "observed_peak_m3s": float(obs.max()),
        "simulated_peak_m3s": float(sim.max()),
        "peak_error_pct": float(100.0 * (sim.max() - obs.max()) / obs.max()),
        "peak_timing_error_hr": float((sim_peak_time - obs_peak_time).total_seconds() / 3600.0),
        "observed_volume_m3": obs_volume,
        "simulated_volume_m3": sim_volume,
        "volume_error_pct": float(100.0 * (sim_volume - obs_volume) / obs_volume),
    }


def analyze() -> None:
    design = pd.read_csv(DESIGN_FILE)
    observed = load_observed()
    records = []
    errors = []
    for _, sample in design.iterrows():
        run_id = sample["run_id"]
        qout = RUNS_DIR / run_id / "outputs" / "SMF_Outlet.qout"
        if not qout.exists():
            continue
        try:
            record = {"run_id": run_id}
            for event, (start, end) in EVENTS.items():
                obs, sim = aligned_event(qout, observed, start, end)
                for metric, value in event_metrics(obs, sim).items():
                    record[f"{event}_{metric}"] = value
            records.append(record)
        except Exception as exc:
            errors.append({"run_id": run_id, "error": f"{type(exc).__name__}: {exc}"})
    metrics = pd.DataFrame(records).sort_values("run_id") if records else pd.DataFrame()
    metrics.to_csv(EXPERIMENT_DIR / "metrics.csv", index=False)
    if not metrics.empty:
        design.merge(metrics, on="run_id", how="inner").to_csv(
            EXPERIMENT_DIR / "design_and_metrics.csv", index=False
        )
    pd.DataFrame(errors, columns=["run_id", "error"]).to_csv(
        EXPERIMENT_DIR / "analysis_errors.csv", index=False
    )
    print(f"Scored {len(metrics)} runs; analysis errors: {len(errors)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("prepare")
    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--workers", type=int, default=2)
    run_parser.add_argument("--timeout-seconds", type=int, default=3600)
    run_parser.add_argument("--run-id", action="append", dest="run_ids")
    subparsers.add_parser("analyze")
    args = parser.parse_args()

    if args.command == "prepare":
        prepare()
    elif args.command == "run":
        if args.workers < 1:
            parser.error("--workers must be at least 1")
        run_ensemble(args.workers, args.timeout_seconds, args.run_ids)
    elif args.command == "analyze":
        analyze()


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        raise
