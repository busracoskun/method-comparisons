# Semi-synthetic results

Results of removing one modality from the complete cases (20% or 70% of patients; MCAR, MAR, or MNAR; 100 repetitions each), imputing it, refitting each method, and comparing the refit with that method's complete-data reference fit. Column names are explained in the [results glossary](../README.md#column-glossary).

## Main comparison

The main comparison covers 13 methods in ADNI: MOFA, GFA, iCluster, FABIA, sGCCA, O2PLS, CIA, MCIA, JIVE, BIDIFAC, SLIDE, CMF, and tICA. TCGA has the same methods except CIA and O2PLS, which accept only two modalities (11 methods). intNMF is reported separately below.

| File | Contents | Used for |
|---|---|---|
| `adni_semi_synthetic_results.csv` | Raw ADNI output: one row per task, removed modality, and method, including imputation and fit status | Source of the tables below |
| `tcga_semi_synthetic_results.csv` | The same for TCGA | Source of the tables below |
| `recovery_metrics_by_repetition.csv` | Both datasets in one tidy table, one row per repetition | Recomputing every recovery summary |
| `recovery_metric_summary.csv` | Mean, median, and 2.5th-97.5th percentiles of every recovery metric per dataset, method, removed modality, mechanism, and rate | Numbers quoted in the Results text |
| `recovery_full_metric_summary.csv` | The same summaries in the layout used by the heatmaps, including timing and realized rate (TCGA rows for CIA and O2PLS are present but empty) | Figures 6 and 7 |
| `recovery_fit_success_counts.csv` | Expected, successful, failed, and absent repetitions per condition | Fitting reliability |
| `feature_recovery_plotted_values.csv` | Feature-ranking agreement, averaged over mechanisms, as drawn | Figure S6 |
| `patient_feature_recovery_plotted_values.csv` | Patient-level RV against top-50 feature overlap, per method and condition | Figure S7 |
| `tcga_cia_o2pls_baseline_failures.csv` | Records showing that CIA and O2PLS could not produce a TCGA reference fit (they accept two modalities only) | Explains their exclusion from TCGA |

## Repetitions shown in the UMAP figures

The repetitions were chosen from the metrics alone, before any embedding was drawn.

| File | Contents | Used for |
|---|---|---|
| `adni_gene_tica_umap_selection.csv`, `adni_meta_tica_umap_selection.csv`, `tcga_methylation_tica_umap_selection.csv`, `tcga_rppa_tica_umap_selection.csv` | The tICA repetition shown for each dataset and removed modality, its seed, and its saved and redrawn RV values | Figure 8 |
| `mcia_gfa_umap_selection.csv` | The MCIA and GFA repetitions closest to the median RV | Figures S8 and S9 |

## intNMF sensitivity analysis (Figure S10)

intNMF needs nonnegative inputs, which changes the scale of its reconstructions, so it is reported separately. In the main TCGA run, the intNMF reference fit failed. intNMF was therefore rerun on TCGA on its own (`run_benchmark.py tcga-semisynthetic --methods intnmf --tcga-intnmf-repair`), which uses a different scenario seed and so different missingness masks. Those TCGA results are descriptive and are not paired with the other methods.

| File | Contents |
|---|---|
| `intnmf_sensitivity_metrics_by_repetition.csv` | intNMF recovery metrics for both datasets, one row per repetition |
| `intnmf_sensitivity_metric_summary.csv` | Summaries of those metrics per condition |
| `intnmf_recovery_plotted_values.csv` | The values drawn in Figure S10 |
| `adni_intnmf_checkpoint_records.csv` | ADNI intNMF records taken from the main run's task checkpoints |
| `tcga_intnmf_original_baseline_failure_records.csv` | TCGA records from the main run, where the intNMF reference fit failed |
| `tcga_intnmf_repaired_recovery_records.csv` | TCGA records from the separate intNMF rerun |
