# tRIBS Latin Hypercube Ensemble Analysis

## Executive summary

- All **100/100 simulations completed successfully**; no run or scoring failures were detected. Each outlet hydrograph contains 47,232 records and reaches the required 2,952-hour endpoint.
- The recommended equal-weight, multi-event member is **run_026** with a within-ensemble score of **0.823**. It gives August NSE/KGE of **0.858/0.549** and September NSE/KGE of **0.762/0.778**.
- The active reference result is strongly event-dependent: August NSE/KGE is **0.941/0.835**, but September is **-3.060/-0.987** with **+154.7%** bias.
- **run_026** substantially corrects the September problem (PBIAS **+2.5%**) but underpredicts August volume by **-34.0%**. No sampled member matches the reference's August fit while also fitting September.
- The dominant trade-off is physical and systematic: lower `FLOWEXP` strongly improves August, while higher `FLOWEXP` improves September. Channel roughness also favors September more than August. This creates a clear cross-event Pareto frontier.

## What “best” means

The multi-event score is the equal-weight mean of eight within-ensemble percentile qualities: NSE, KGE, absolute peak error, and absolute volume error for each of the two events. Higher is better. PBIAS was not scored separately because, for these fixed windows, it is nearly identical to volume error; including both would double-count volume. Timing error was excluded because it was almost invariant across the ensemble.

This score is suitable for selecting a balanced screening candidate, not a universal optimum. If project priorities assign different event or metric weights, the preferred run can change.

## Recommended and alternative selections

| Selection | Run | Aug KGE | Sep KGE | Aug NSE | Sep NSE | Reason |
|---|---:|---:|---:|---:|---:|---|
| Equal-weight multi-event | run_026 | 0.549 | 0.778 | 0.858 | 0.762 | Highest composite score |
| Maximize worst-event KGE | run_065 | 0.584 | 0.581 | 0.890 | 0.198 | Most even KGE across events |
| August priority | run_042 | 0.796 | -0.627 | 0.936 | -2.403 | Maximum August KGE |
| September priority | run_078 | 0.121 | 0.907 | 0.474 | 0.855 | Maximum September KGE |
| Existing reference | reference | 0.835 | -0.987 | 0.941 | -3.060 | Current active-model output |

## Top 10 multi-event runs

| Run | Score | Aug NSE | Aug KGE | Aug PBIAS % | Sep NSE | Sep KGE | Sep PBIAS % |
|---|---|---|---|---|---|---|---|
| run_026 | 0.823 | 0.858 | 0.549 | -34.0 | 0.762 | 0.778 | +2.5 |
| run_003 | 0.770 | 0.805 | 0.436 | -40.8 | 0.790 | 0.863 | +1.2 |
| run_067 | 0.756 | 0.872 | 0.523 | -36.4 | 0.728 | 0.758 | -18.6 |
| run_053 | 0.744 | 0.836 | 0.511 | -38.0 | 0.743 | 0.760 | -12.0 |
| run_099 | 0.721 | 0.857 | 0.484 | -40.1 | 0.490 | 0.745 | -5.7 |
| run_011 | 0.696 | 0.879 | 0.528 | -36.8 | 0.502 | 0.651 | +2.0 |
| run_046 | 0.689 | 0.877 | 0.575 | -32.5 | 0.592 | 0.595 | +22.5 |
| run_065 | 0.677 | 0.890 | 0.584 | -32.9 | 0.198 | 0.581 | -3.3 |
| run_025 | 0.676 | 0.792 | 0.468 | -42.0 | 0.751 | 0.732 | -22.6 |
| run_075 | 0.676 | 0.861 | 0.512 | -36.4 | 0.558 | 0.677 | +8.4 |

## Parameters for run_026

| Parameter | Best value | Reference | Units |
|---|---|---|---|
| Ks_soil_1 | 21.9637 | 30 | mm/hr |
| Ks_soil_2 | 31.0605 | 156 | mm/hr |
| Ks_soil_3 | 201.434 | 432 | mm/hr |
| Ks_soil_4 | 31.7181 | 30 | mm/hr |
| Ks_soil_5 | 193.594 | 606 | mm/hr |
| ThetaS_n_soil_1 | 0.254966 | 0.25 | m3/m3 |
| ThetaS_n_soil_2 | 0.344401 | 0.25 | m3/m3 |
| ThetaS_n_soil_3 | 0.397602 | 0.35 | m3/m3 |
| ThetaS_n_soil_4 | 0.185242 | 0.18 | m3/m3 |
| ThetaS_n_soil_5 | 0.358435 | 0.35 | m3/m3 |
| f_soil_1 | 0.000600482 | 0.001 | 1/mm |
| f_soil_2 | 0.0309006 | 0.001 | 1/mm |
| f_soil_3 | 0.00164886 | 0.001 | 1/mm |
| f_soil_4 | 0.00120457 | 0.001 | 1/mm |
| f_soil_5 | 0.000215897 | 0.001 | 1/mm |
| CHANNELROUGHNESS | 0.0693015 | 0.035 | nounits |
| CHANNELCONDUCTIVITY | 114.419 | 100 | mm/hr |
| KINEMVELCOEF | 2.41131 | 10 | nounits |
| FLOWEXP | 1.16865 | 0.6 | nounits |

## Sensitivity findings

Spearman correlation measures global monotonic association. PRCC additionally controls for the other 18 sampled parameters, assuming their effects are adequately monotonic. The strongest controlled associations with the multi-event score are:

| parameter | PRCC | p_value | significant_0.05 |
|---|---|---|---|
| FLOWEXP | -0.603 | 3.06e-11 | True |
| CHANNELCONDUCTIVITY | -0.46 | 1.51e-06 | True |
| KINEMVELCOEF | 0.328 | 0.000857 | True |
| CHANNELROUGHNESS | 0.325 | 0.000952 | True |
| f_soil_1 | 0.286 | 0.00398 | True |
| ThetaS_n_soil_1 | -0.232 | 0.0202 | True |

The event-level sensitivity heatmap should be read carefully: a parameter may improve one event and degrade the other. `FLOWEXP` is the clearest example and is the main reason a single calibration does not dominate both events.

## Ensemble-wide findings

- Every LHS member underpredicts August volume: PBIAS ranges from **-73.6% to -17.0%**. The reference underprediction is only **-8.1%**.
- September PBIAS spans **-58.5% to +104.5%**, so the sampled space brackets the observed volume and supports useful calibration there.
- The two-event KGE Pareto frontier contains **10 runs**. Moving toward the best August solution steadily sacrifices September performance and vice versa.
- The median recorded runtime for non-resumed members was **384 seconds** per simulation using two concurrent workers.

## Figures

1. [Observed and ensemble hydrographs](figures/fig01_event_hydrographs.png)
2. [Cross-event KGE trade-off](figures/fig02_cross_event_tradeoff.png)
3. [Global sensitivity heatmap](figures/fig03_sensitivity_heatmap.png)
4. [PRCC sensitivity of the multi-event score](figures/fig04_prcc_multi_event_score.png)
5. [Best parameter profile within sampled bounds](figures/fig05_best_parameter_profile.png)
6. [Metric distributions versus reference](figures/fig06_metric_distributions.png)

## Recommended next step

Use **run_026** as the balanced candidate, but do not treat it as a final calibrated model yet. Run a second-stage targeted design around the Pareto region, concentrating on `FLOWEXP`, `CHANNELROUGHNESS`, `CHANNELCONDUCTIVITY`, and the soil parameters identified by PRCC. Include the reference boundary values—especially the lower `FLOWEXP` bound—because an LHS does not sample exact endpoints. Then reserve at least one independent storm for validation.

If August flood reproduction is the primary decision objective, retain the reference or use the August-priority Pareto member rather than the equal-weight choice. If reliable behavior across both events is the objective, run_026 is the strongest member under the stated scoring rule.

## Limitations

- One hundred samples across 19 dimensions is an efficient screening experiment, not exhaustive optimization.
- LHS plus correlation does not provide formal Sobol variance-decomposition indices.
- Parameter interactions and non-monotonic responses may be understated by Spearman and PRCC.
- Results cover one forcing period and two scored events; independent validation has not been performed.
- The “reference” comparison uses `results/SMF_Outlet.qout` associated with the active input/soil files. The input and soil hashes match the ensemble provenance, but the output file itself does not embed those hashes.
- The multi-event ranking is conditional on equal event and criterion weights.

## Reproducibility

- Sample count: 100
- Independent dimensions: 19
- LHS seed: 20261126
- Parameter design: [design.csv](design.csv)
- Combined parameters and raw metrics: [design_and_metrics.csv](design_and_metrics.csv)
- Ranked results: [analytics/ranked_runs.csv](analytics/ranked_runs.csv)
- Parameter metadata: [parameter_metadata.csv](parameter_metadata.csv)
- Provenance and source hashes: [provenance.json](provenance.json)
