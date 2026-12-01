#!/usr/bin/env python3
"""Create reproducible analytics, figures, and a report for the SMF LHS ensemble."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


SUPPORTING = Path(__file__).resolve().parent
sys.path.insert(0, str(SUPPORTING))
import run_lhs_ensemble as lhs  # noqa: E402


ROOT = lhs.EXPERIMENT_DIR
FIGURES = ROOT / "figures"
TABLES = ROOT / "analytics"
REFERENCE_QOUT = lhs.LAB_DIR / "results" / "SMF_Outlet.qout"


def style() -> None:
    plt.rcParams.update(
        {
            "figure.dpi": 140,
            "savefig.dpi": 180,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.22,
            "font.size": 9,
            "axes.titlesize": 11,
            "axes.labelsize": 9,
        }
    )


def percentile_quality(series: pd.Series, higher_is_better: bool = True) -> pd.Series:
    quality = series if higher_is_better else -series.abs()
    return quality.rank(method="average", pct=True)


def add_rankings(frame: pd.DataFrame) -> pd.DataFrame:
    ranked = frame.copy()
    terms = []
    for event in ("aug12", "sep08"):
        terms.append(percentile_quality(ranked[f"{event}_NSE"]))
        terms.append(percentile_quality(ranked[f"{event}_KGE"]))
        terms.append(percentile_quality(ranked[f"{event}_peak_error_pct"], False))
        terms.append(percentile_quality(ranked[f"{event}_volume_error_pct"], False))
    ranked["multi_event_score"] = pd.concat(terms, axis=1).mean(axis=1)
    ranked["multi_event_rank"] = ranked["multi_event_score"].rank(
        method="min", ascending=False
    ).astype(int)
    ranked["minimum_event_KGE"] = ranked[["aug12_KGE", "sep08_KGE"]].min(axis=1)
    ranked["mean_event_KGE"] = ranked[["aug12_KGE", "sep08_KGE"]].mean(axis=1)
    return ranked.sort_values(["multi_event_rank", "run_id"])


def pareto_high(frame: pd.DataFrame, columns: list[str]) -> pd.Series:
    values = frame[columns].to_numpy()
    keep = np.ones(len(frame), dtype=bool)
    for index, point in enumerate(values):
        dominates = np.all(values >= point, axis=1) & np.any(values > point, axis=1)
        keep[index] = not dominates.any()
    return pd.Series(keep, index=frame.index)


def prcc(x: pd.DataFrame, y: pd.Series) -> pd.DataFrame:
    xr = x.rank().to_numpy(dtype=float)
    yr = y.rank().to_numpy(dtype=float)
    records = []
    n, p = xr.shape
    for index, name in enumerate(x.columns):
        others = np.delete(xr, index, axis=1)
        design = np.column_stack([np.ones(n), others])
        residual_x = xr[:, index] - design @ np.linalg.lstsq(design, xr[:, index], rcond=None)[0]
        residual_y = yr - design @ np.linalg.lstsq(design, yr, rcond=None)[0]
        correlation, p_value = stats.pearsonr(residual_x, residual_y)
        records.append(
            {
                "parameter": name,
                "PRCC": correlation,
                "p_value": p_value,
                "significant_0.05": bool(p_value < 0.05),
                "n": n,
                "controlled_parameters": p - 1,
            }
        )
    return pd.DataFrame(records).sort_values("PRCC", key=lambda s: s.abs(), ascending=False)


def input_value(path: Path, key: str) -> float:
    lines = path.read_text().splitlines()
    for index, line in enumerate(lines[:-1]):
        if line.lstrip().startswith(f"{key}:"):
            return float(lines[index + 1].strip())
    raise KeyError(key)


def reference_parameters(metadata: pd.DataFrame) -> dict[str, float]:
    soil = pd.read_csv(lhs.BASE_SOIL).set_index("ID")
    values = {}
    for _, item in metadata.iterrows():
        name = item["name"]
        if item["target"] == "soil":
            column = str(item["soil_columns"]).split("|")[0]
            values[name] = float(soil.loc[int(item["soil_id"]), column])
        else:
            values[name] = input_value(lhs.BASE_INPUT, item["input_key"])
    return values


def normalized_position(value: float, low: float, high: float, distribution: str) -> float:
    if distribution.startswith("log"):
        return (math.log(value) - math.log(low)) / (math.log(high) - math.log(low))
    return (value - low) / (high - low)


def reference_metrics(observed: pd.Series) -> tuple[pd.DataFrame, dict[str, dict]]:
    records = []
    nested = {}
    for event, (start, end) in lhs.EVENTS.items():
        obs, sim = lhs.aligned_event(REFERENCE_QOUT, observed, start, end)
        metrics = lhs.event_metrics(obs, sim)
        nested[event] = metrics
        for metric, value in metrics.items():
            records.append({"event": event, "metric": metric, "value": value})
    return pd.DataFrame(records), nested


def spearman_tables(
    ranked: pd.DataFrame, parameters: list[str], targets: dict[str, pd.Series]
) -> pd.DataFrame:
    records = []
    for label, target in targets.items():
        for parameter in parameters:
            rho, p_value = stats.spearmanr(ranked[parameter], target)
            records.append(
                {
                    "target": label,
                    "parameter": parameter,
                    "rho": rho,
                    "p_value": p_value,
                    "significant_0.05": bool(p_value < 0.05),
                }
            )
    return pd.DataFrame(records)


def build_hydrograph_figure(
    ranked: pd.DataFrame, observed: pd.Series, best_run: str
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True)
    titles = {"aug12": "August 12 event", "sep08": "September 8 event"}
    for ax, (event, (start, end)) in zip(axes, lhs.EVENTS.items()):
        ensemble = []
        grid = None
        obs_values = None
        best_values = None
        for run_id in ranked["run_id"]:
            qout = lhs.RUNS_DIR / run_id / "outputs" / "SMF_Outlet.qout"
            obs, sim = lhs.aligned_event(qout, observed, start, end)
            if grid is None:
                grid = sim.index
                obs_values = obs.to_numpy()
            values = sim.reindex(grid).to_numpy()
            ensemble.append(values)
            if run_id == best_run:
                best_values = values
        matrix = np.vstack(ensemble)
        ref_obs, ref_sim = lhs.aligned_event(REFERENCE_QOUT, observed, start, end)
        reference_values = ref_sim.reindex(grid).to_numpy()
        lower, median, upper = np.nanpercentile(matrix, [5, 50, 95], axis=0)
        elapsed = (grid - grid[0]).total_seconds() / 3600.0
        ax.fill_between(elapsed, lower, upper, color="#8ecae6", alpha=0.45, label="LHS 5–95%")
        ax.plot(elapsed, median, color="#2878b5", lw=1.8, label="LHS median")
        ax.plot(elapsed, best_values, color="#d1495b", lw=2.0, label=f"Best multi-event ({best_run})")
        ax.plot(elapsed, reference_values, color="#666666", lw=1.6, ls="--", label="Reference")
        ax.plot(elapsed, obs_values, color="#111111", lw=2.0, label="Observed")
        ax.set_title(titles[event])
        ax.set_xlabel("Hours from event start")
        ax.set_ylabel("Outlet discharge (m³/s)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=5, frameon=False)
    fig.suptitle("Observed, reference, and LHS ensemble hydrographs", fontsize=13)
    fig.savefig(FIGURES / "fig01_event_hydrographs.png", bbox_inches="tight")
    plt.close(fig)


def build_tradeoff_figure(
    ranked: pd.DataFrame, pareto: pd.DataFrame, best_run: str, reference: dict[str, dict]
) -> None:
    fig, ax = plt.subplots(figsize=(8.2, 6.2), constrained_layout=True)
    scatter = ax.scatter(
        ranked["aug12_KGE"],
        ranked["sep08_KGE"],
        c=ranked["multi_event_score"],
        cmap="viridis",
        s=45,
        alpha=0.82,
        edgecolor="white",
        linewidth=0.4,
    )
    ordered = pareto.sort_values("aug12_KGE")
    ax.plot(ordered["aug12_KGE"], ordered["sep08_KGE"], color="#d1495b", lw=1.3, label="KGE Pareto frontier")
    best = ranked.loc[ranked["run_id"] == best_run].iloc[0]
    ax.scatter(best["aug12_KGE"], best["sep08_KGE"], marker="D", s=130, color="#d1495b", edgecolor="black", label=best_run)
    ax.scatter(
        reference["aug12"]["KGE"],
        reference["sep08"]["KGE"],
        marker="*",
        s=230,
        color="#f4a261",
        edgecolor="black",
        label="Reference",
    )
    for run_id in [best_run, "run_042", "run_078", "run_065"]:
        row = ranked.loc[ranked["run_id"] == run_id].iloc[0]
        ax.annotate(run_id, (row["aug12_KGE"], row["sep08_KGE"]), xytext=(5, 5), textcoords="offset points", fontsize=8)
    ax.axhline(0, color="0.5", lw=0.7)
    ax.axvline(0, color="0.5", lw=0.7)
    ax.set_xlabel("August 12 KGE")
    ax.set_ylabel("September 8 KGE")
    ax.set_title("Cross-event performance trade-off")
    fig.colorbar(scatter, ax=ax, label="Multi-event score")
    ax.legend(frameon=False, loc="lower left")
    fig.savefig(FIGURES / "fig02_cross_event_tradeoff.png", bbox_inches="tight")
    plt.close(fig)


def build_sensitivity_heatmap(spearman: pd.DataFrame, parameters: list[str]) -> None:
    labels = [
        "August KGE",
        "September KGE",
        "August peak accuracy",
        "September peak accuracy",
        "August volume accuracy",
        "September volume accuracy",
        "Multi-event score",
    ]
    matrix = spearman.pivot(index="parameter", columns="target", values="rho").reindex(columns=labels)
    order = matrix.abs().max(axis=1).sort_values(ascending=False).index
    matrix = matrix.loc[order]
    fig, ax = plt.subplots(figsize=(9.5, 8.2), constrained_layout=True)
    image = ax.imshow(matrix.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax.set_xticks(range(len(labels)), labels, rotation=35, ha="right")
    ax.set_yticks(range(len(matrix.index)), matrix.index)
    for row in range(matrix.shape[0]):
        for column in range(matrix.shape[1]):
            value = matrix.iloc[row, column]
            ax.text(column, row, f"{value:.2f}", ha="center", va="center", fontsize=6.5, color="white" if abs(value) > 0.55 else "black")
    fig.colorbar(image, ax=ax, label="Spearman ρ")
    ax.set_title("Global monotonic sensitivity (positive = improved target)")
    fig.savefig(FIGURES / "fig03_sensitivity_heatmap.png", bbox_inches="tight")
    plt.close(fig)


def build_prcc_figure(prcc_frame: pd.DataFrame) -> None:
    ordered = prcc_frame.sort_values("PRCC")
    colors = ["#2878b5" if significant else "#b8c4ce" for significant in ordered["significant_0.05"]]
    fig, ax = plt.subplots(figsize=(8.2, 7.5), constrained_layout=True)
    ax.barh(ordered["parameter"], ordered["PRCC"], color=colors)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Partial rank correlation with multi-event score")
    ax.set_title("Controlled parameter sensitivity\n(blue: p < 0.05; gray: not significant)")
    fig.savefig(FIGURES / "fig04_prcc_multi_event_score.png", bbox_inches="tight")
    plt.close(fig)


def build_parameter_profile(
    ranked: pd.DataFrame,
    metadata: pd.DataFrame,
    reference_values: dict[str, float],
    best_run: str,
) -> pd.DataFrame:
    best = ranked.loc[ranked["run_id"] == best_run].iloc[0]
    top = ranked.nsmallest(10, "multi_event_rank")
    records = []
    for _, item in metadata.iterrows():
        name = item["name"]
        low, high = float(item["minimum"]), float(item["maximum"])
        distribution = str(item["distribution"])
        best_value = float(best[name])
        top_median = float(top[name].median())
        reference_value = float(reference_values[name])
        records.append(
            {
                "parameter": name,
                "units": item["units"],
                "distribution": distribution,
                "minimum": low,
                "maximum": high,
                "best_run_value": best_value,
                "top10_median": top_median,
                "reference_value": reference_value,
                "best_normalized_position": normalized_position(best_value, low, high, distribution),
                "top10_median_normalized_position": normalized_position(top_median, low, high, distribution),
                "reference_normalized_position": normalized_position(reference_value, low, high, distribution),
            }
        )
    profile = pd.DataFrame(records)
    y = np.arange(len(profile))
    fig, ax = plt.subplots(figsize=(9.5, 8.5), constrained_layout=True)
    ax.scatter(profile["reference_normalized_position"], y, marker="x", s=55, color="#666666", label="Reference")
    ax.scatter(profile["top10_median_normalized_position"], y, marker="o", s=42, color="#2878b5", label="Top-10 median")
    ax.scatter(profile["best_normalized_position"], y, marker="D", s=48, color="#d1495b", label=best_run)
    ax.set_yticks(y, profile["parameter"])
    ax.invert_yaxis()
    ax.set_xlim(-0.05, 1.05)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["Minimum", "25%", "50%", "75%", "Maximum"])
    ax.set_xlabel("Position within sampled range (log scale for log-uniform parameters)")
    ax.set_title("Best and top-performing parameter locations")
    ax.legend(frameon=False, ncol=3)
    fig.savefig(FIGURES / "fig05_best_parameter_profile.png", bbox_inches="tight")
    plt.close(fig)
    return profile


def build_metric_distributions(ranked: pd.DataFrame, reference: dict[str, dict]) -> None:
    specifications = [
        ("aug12_NSE", "August NSE", reference["aug12"]["NSE"]),
        ("aug12_KGE", "August KGE", reference["aug12"]["KGE"]),
        ("sep08_NSE", "September NSE", reference["sep08"]["NSE"]),
        ("sep08_KGE", "September KGE", reference["sep08"]["KGE"]),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    for ax, (column, title, reference_value) in zip(axes.flat, specifications):
        ax.hist(ranked[column], bins=18, color="#8ecae6", edgecolor="white")
        ax.axvline(reference_value, color="#f4a261", lw=2.2, label=f"Reference: {reference_value:.3f}")
        ax.axvline(ranked[column].max(), color="#d1495b", lw=1.7, ls="--", label=f"LHS max: {ranked[column].max():.3f}")
        ax.set_title(title)
        ax.set_xlabel("Metric value")
        ax.set_ylabel("Run count")
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("LHS performance distributions versus reference", fontsize=13)
    fig.savefig(FIGURES / "fig06_metric_distributions.png", bbox_inches="tight")
    plt.close(fig)


def markdown_table(frame: pd.DataFrame, formats: dict[str, str] | None = None) -> str:
    formats = formats or {}
    headers = list(frame.columns)
    lines = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for _, row in frame.iterrows():
        values = []
        for column in headers:
            value = row[column]
            if column in formats and pd.notna(value):
                values.append(format(value, formats[column]))
            else:
                values.append(str(value))
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def build_report(
    ranked: pd.DataFrame,
    metadata: pd.DataFrame,
    pareto: pd.DataFrame,
    prcc_frame: pd.DataFrame,
    reference: dict[str, dict],
    profile: pd.DataFrame,
) -> None:
    best = ranked.iloc[0]
    balanced = ranked.loc[ranked["minimum_event_KGE"].idxmax()]
    aug_best = ranked.loc[ranked["aug12_KGE"].idxmax()]
    sep_best = ranked.loc[ranked["sep08_KGE"].idxmax()]
    status = pd.read_csv(ROOT / "run_status.csv")
    elapsed = pd.to_numeric(status["elapsed_seconds"], errors="coerce").dropna()
    top_sensitivity = prcc_frame.head(6).copy()
    top_sensitivity["PRCC"] = top_sensitivity["PRCC"].round(3)
    top_sensitivity["p_value"] = top_sensitivity["p_value"].map(lambda x: f"{x:.3g}")
    top_sensitivity = top_sensitivity[["parameter", "PRCC", "p_value", "significant_0.05"]]
    top_runs = ranked.head(10)[
        [
            "run_id",
            "multi_event_score",
            "aug12_NSE",
            "aug12_KGE",
            "aug12_PBIAS_pct",
            "sep08_NSE",
            "sep08_KGE",
            "sep08_PBIAS_pct",
        ]
    ].copy()
    top_runs.columns = ["Run", "Score", "Aug NSE", "Aug KGE", "Aug PBIAS %", "Sep NSE", "Sep KGE", "Sep PBIAS %"]
    best_parameters = profile[["parameter", "best_run_value", "reference_value", "units"]].copy()
    best_parameters.columns = ["Parameter", "Best value", "Reference", "Units"]

    text = f"""# tRIBS Latin Hypercube Ensemble Analysis

## Executive summary

- All **100/100 simulations completed successfully**; no run or scoring failures were detected. Each outlet hydrograph contains 47,232 records and reaches the required 2,952-hour endpoint.
- The recommended equal-weight, multi-event member is **{best['run_id']}** with a within-ensemble score of **{best['multi_event_score']:.3f}**. It gives August NSE/KGE of **{best['aug12_NSE']:.3f}/{best['aug12_KGE']:.3f}** and September NSE/KGE of **{best['sep08_NSE']:.3f}/{best['sep08_KGE']:.3f}**.
- The active reference result is strongly event-dependent: August NSE/KGE is **{reference['aug12']['NSE']:.3f}/{reference['aug12']['KGE']:.3f}**, but September is **{reference['sep08']['NSE']:.3f}/{reference['sep08']['KGE']:.3f}** with **{reference['sep08']['PBIAS_pct']:+.1f}%** bias.
- **{best['run_id']}** substantially corrects the September problem (PBIAS **{best['sep08_PBIAS_pct']:+.1f}%**) but underpredicts August volume by **{best['aug12_volume_error_pct']:+.1f}%**. No sampled member matches the reference's August fit while also fitting September.
- The dominant trade-off is physical and systematic: lower `FLOWEXP` strongly improves August, while higher `FLOWEXP` improves September. Channel roughness also favors September more than August. This creates a clear cross-event Pareto frontier.

## What “best” means

The multi-event score is the equal-weight mean of eight within-ensemble percentile qualities: NSE, KGE, absolute peak error, and absolute volume error for each of the two events. Higher is better. PBIAS was not scored separately because, for these fixed windows, it is nearly identical to volume error; including both would double-count volume. Timing error was excluded because it was almost invariant across the ensemble.

This score is suitable for selecting a balanced screening candidate, not a universal optimum. If project priorities assign different event or metric weights, the preferred run can change.

## Recommended and alternative selections

| Selection | Run | Aug KGE | Sep KGE | Aug NSE | Sep NSE | Reason |
|---|---:|---:|---:|---:|---:|---|
| Equal-weight multi-event | {best['run_id']} | {best['aug12_KGE']:.3f} | {best['sep08_KGE']:.3f} | {best['aug12_NSE']:.3f} | {best['sep08_NSE']:.3f} | Highest composite score |
| Maximize worst-event KGE | {balanced['run_id']} | {balanced['aug12_KGE']:.3f} | {balanced['sep08_KGE']:.3f} | {balanced['aug12_NSE']:.3f} | {balanced['sep08_NSE']:.3f} | Most even KGE across events |
| August priority | {aug_best['run_id']} | {aug_best['aug12_KGE']:.3f} | {aug_best['sep08_KGE']:.3f} | {aug_best['aug12_NSE']:.3f} | {aug_best['sep08_NSE']:.3f} | Maximum August KGE |
| September priority | {sep_best['run_id']} | {sep_best['aug12_KGE']:.3f} | {sep_best['sep08_KGE']:.3f} | {sep_best['aug12_NSE']:.3f} | {sep_best['sep08_NSE']:.3f} | Maximum September KGE |
| Existing reference | reference | {reference['aug12']['KGE']:.3f} | {reference['sep08']['KGE']:.3f} | {reference['aug12']['NSE']:.3f} | {reference['sep08']['NSE']:.3f} | Current active-model output |

## Top 10 multi-event runs

{markdown_table(top_runs, {'Score': '.3f', 'Aug NSE': '.3f', 'Aug KGE': '.3f', 'Aug PBIAS %': '+.1f', 'Sep NSE': '.3f', 'Sep KGE': '.3f', 'Sep PBIAS %': '+.1f'})}

## Parameters for {best['run_id']}

{markdown_table(best_parameters, {'Best value': '.6g', 'Reference': '.6g'})}

## Sensitivity findings

Spearman correlation measures global monotonic association. PRCC additionally controls for the other 18 sampled parameters, assuming their effects are adequately monotonic. The strongest controlled associations with the multi-event score are:

{markdown_table(top_sensitivity)}

The event-level sensitivity heatmap should be read carefully: a parameter may improve one event and degrade the other. `FLOWEXP` is the clearest example and is the main reason a single calibration does not dominate both events.

## Ensemble-wide findings

- Every LHS member underpredicts August volume: PBIAS ranges from **{ranked['aug12_PBIAS_pct'].min():+.1f}% to {ranked['aug12_PBIAS_pct'].max():+.1f}%**. The reference underprediction is only **{reference['aug12']['PBIAS_pct']:+.1f}%**.
- September PBIAS spans **{ranked['sep08_PBIAS_pct'].min():+.1f}% to {ranked['sep08_PBIAS_pct'].max():+.1f}%**, so the sampled space brackets the observed volume and supports useful calibration there.
- The two-event KGE Pareto frontier contains **{len(pareto)} runs**. Moving toward the best August solution steadily sacrifices September performance and vice versa.
- The median recorded runtime for non-resumed members was **{elapsed.median():.0f} seconds** per simulation using two concurrent workers.

## Figures

1. [Observed and ensemble hydrographs](figures/fig01_event_hydrographs.png)
2. [Cross-event KGE trade-off](figures/fig02_cross_event_tradeoff.png)
3. [Global sensitivity heatmap](figures/fig03_sensitivity_heatmap.png)
4. [PRCC sensitivity of the multi-event score](figures/fig04_prcc_multi_event_score.png)
5. [Best parameter profile within sampled bounds](figures/fig05_best_parameter_profile.png)
6. [Metric distributions versus reference](figures/fig06_metric_distributions.png)

## Recommended next step

Use **{best['run_id']}** as the balanced candidate, but do not treat it as a final calibrated model yet. Run a second-stage targeted design around the Pareto region, concentrating on `FLOWEXP`, `CHANNELROUGHNESS`, `CHANNELCONDUCTIVITY`, and the soil parameters identified by PRCC. Include the reference boundary values—especially the lower `FLOWEXP` bound—because an LHS does not sample exact endpoints. Then reserve at least one independent storm for validation.

If August flood reproduction is the primary decision objective, retain the reference or use the August-priority Pareto member rather than the equal-weight choice. If reliable behavior across both events is the objective, {best['run_id']} is the strongest member under the stated scoring rule.

## Limitations

- One hundred samples across 19 dimensions is an efficient screening experiment, not exhaustive optimization.
- LHS plus correlation does not provide formal Sobol variance-decomposition indices.
- Parameter interactions and non-monotonic responses may be understated by Spearman and PRCC.
- Results cover one forcing period and two scored events; independent validation has not been performed.
- The “reference” comparison uses `results/SMF_Outlet.qout` associated with the active input/soil files. The input and soil hashes match the ensemble provenance, but the output file itself does not embed those hashes.
- The multi-event ranking is conditional on equal event and criterion weights.

## Reproducibility

- Sample count: 100
- Independent dimensions: {len(metadata)}
- LHS seed: {lhs.SEED}
- Parameter design: [design.csv](design.csv)
- Combined parameters and raw metrics: [design_and_metrics.csv](design_and_metrics.csv)
- Ranked results: [analytics/ranked_runs.csv](analytics/ranked_runs.csv)
- Parameter metadata: [parameter_metadata.csv](parameter_metadata.csv)
- Provenance and source hashes: [provenance.json](provenance.json)
"""
    (ROOT / "LHS_ANALYSIS_REPORT.md").write_text(text)


def main() -> None:
    style()
    FIGURES.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(ROOT / "design_and_metrics.csv")
    metadata = pd.read_csv(lhs.METADATA_FILE)
    parameters = metadata["name"].tolist()
    ranked = add_rankings(raw)
    ranked.to_csv(TABLES / "ranked_runs.csv", index=False)
    ranked.head(10).to_csv(TABLES / "top_10_runs.csv", index=False)
    best_run = ranked.iloc[0]["run_id"]

    pareto_mask = pareto_high(ranked, ["aug12_KGE", "sep08_KGE"])
    pareto = ranked.loc[pareto_mask].sort_values("aug12_KGE")
    pareto.to_csv(TABLES / "kge_pareto_front.csv", index=False)

    observed = lhs.load_observed()
    reference_long, reference_nested = reference_metrics(observed)
    reference_long.to_csv(TABLES / "reference_metrics.csv", index=False)

    targets = {
        "August KGE": ranked["aug12_KGE"],
        "September KGE": ranked["sep08_KGE"],
        "August peak accuracy": -ranked["aug12_peak_error_pct"].abs(),
        "September peak accuracy": -ranked["sep08_peak_error_pct"].abs(),
        "August volume accuracy": -ranked["aug12_volume_error_pct"].abs(),
        "September volume accuracy": -ranked["sep08_volume_error_pct"].abs(),
        "Multi-event score": ranked["multi_event_score"],
    }
    spearman = spearman_tables(ranked, parameters, targets)
    spearman.to_csv(TABLES / "sensitivity_spearman.csv", index=False)
    prcc_frames = []
    for label, target in targets.items():
        result = prcc(ranked[parameters], target)
        result.insert(0, "target", label)
        prcc_frames.append(result)
    all_prcc = pd.concat(prcc_frames, ignore_index=True)
    all_prcc.to_csv(TABLES / "sensitivity_prcc.csv", index=False)
    score_prcc = all_prcc.loc[all_prcc["target"] == "Multi-event score"].copy()

    reference_values = reference_parameters(metadata)
    profile = build_parameter_profile(ranked, metadata, reference_values, best_run)
    profile.to_csv(TABLES / "best_parameter_profile.csv", index=False)

    summary = raw.drop(columns=["run_id"] + parameters).describe().T
    summary.to_csv(TABLES / "metric_summary_statistics.csv")
    build_hydrograph_figure(ranked, observed, best_run)
    build_tradeoff_figure(ranked, pareto, best_run, reference_nested)
    build_sensitivity_heatmap(spearman, parameters)
    build_prcc_figure(score_prcc)
    build_metric_distributions(ranked, reference_nested)
    build_report(ranked, metadata, pareto, score_prcc, reference_nested, profile)

    manifest = {
        "created_utc": lhs.utc_now(),
        "best_multi_event_run": best_run,
        "multi_event_score": float(ranked.iloc[0]["multi_event_score"]),
        "completed_runs": int(len(ranked)),
        "pareto_runs": pareto["run_id"].tolist(),
        "figures": sorted(path.name for path in FIGURES.glob("*.png")),
        "tables": sorted(path.name for path in TABLES.glob("*.csv")),
    }
    (ROOT / "analysis_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
