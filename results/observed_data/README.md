# Observed-data results

Results of fitting each method to the real, incomplete ADNI and TCGA cohorts under the NA, CC_SF, and MI_SF strategies. Column names are explained in the [results glossary](../README.md#column-glossary).

## Bootstrap analysis (1,000 replicates)

| File | Contents | Used for |
|---|---|---|
| `adni_bootstrap_results.csv` | Raw ADNI bootstrap output: one row per method, strategy, and replicate (for MI_SF, averaged over the five imputations) | Source of the tables below |
| `tcga_bootstrap_results.csv` | The same for TCGA | Source of the tables below |
| `bootstrap_metrics_by_replicate.csv` | Both datasets in one tidy table, one row per dataset, method, strategy, and replicate | Recomputing every bootstrap summary |
| `bootstrap_metric_summary.csv` | Mean, median, and 2.5th-97.5th percentiles of every metric per dataset, method, and strategy | Numbers quoted in the Results text |
| `bootstrap_fit_success_counts.csv` | Per dataset, method, and strategy: expected, recorded, absent, successful, partial, and failed replicates | Fitting reliability (text, Figure S3) |
| `missing_bootstrap_records.csv` | The 48 ADNI replicates that were planned but have no saved record; these are not fitting failures | Fitting reliability |
| `bootstrap_recorded_fit_times.csv` | Recorded elapsed time of every bootstrap record | Run-time summaries |
| `bootstrap_recorded_fit_time_summary.csv` | Summary of those times per dataset, method, and strategy | Run-time summaries |

## Values drawn in the figures

| File | Contents | Used for |
|---|---|---|
| `clinical_alignment_bootstrap_summary.csv` | Bootstrap mean and 2.5th-97.5th percentiles of the clinical-alignment metrics | Figures 3 and 4 (checked against the plotted values) |
| `clinical_alignment_plotted_summary.csv` | The exact values drawn in each panel of Figures 3 and 4 | Figures 3 and 4 |
| `diagnosis_missingness_references.csv` | Rand and adjusted Rand index between diagnosis and modality availability in each cohort, before any model is fitted (ADNI 0.520, TCGA 0.718) | Dashed reference lines in Figures 3 and 4 |
| `adjusted_rand_plotted_values.csv` | Adjusted Rand indices for diagnosis and availability | Figure S2 |
| `tcga_complete_case_adjusted_rand.csv` | TCGA complete-case results with both raw and adjusted Rand index (the complete cases are 91% LGG, which inflates the raw index) | Text and Figure S2 |
| `missingness_by_group.csv` | Number and percentage of patients in each availability pattern, per diagnosis group | Figure 2 |
| `observed_umap_fit_summary.csv` | Which saved fit and seed each observed-data UMAP was drawn from, and how many patients it includes | Figure 5 |

## Full-cohort fits (each method fitted once to the whole cohort)

| File | Contents |
|---|---|
| `full_cohort_historical_metrics_wide.csv` | Full-cohort metrics as recorded in the original runs, one row per dataset, method, and strategy |
| `full_cohort_metrics_by_saved_fit.csv` | The metrics of each saved fit separately (one row per imputation under MI_SF) |
| `full_cohort_metrics_for_publication.csv` | Long-format table of every full-cohort metric, labelled `recorded`, `not_available`, or `undefined_complete_case_missingness`, with the number of finite saved runs behind each. Rebuilt by `code/summaries/format_full_cohort_results.py` |
| `adni_full_cohort_finite_fit_counts_and_means.csv`, `tcga_full_cohort_finite_fit_counts_and_means.csv` | Per metric, the number of saved runs with a finite value and their mean |
| `adni_full_cohort_saved_fits.csv` | ADNI metrics re-scored from each saved fit by `code/observed_data/evaluate_saved_adni_fits.R`, with notes on undefined metrics |
| `tcga_full_cohort_imputation_fits.csv` | TCGA MI_SF full-cohort results of the R methods, one row per imputation |
| `tcga_full_cohort_intnmf_imputation_fits.csv` | TCGA MI_SF full-cohort results of intNMF, from its separate rerun |
| `tcga_full_cohort_mofa_cmf_imputation_fits.csv` | TCGA MI_SF full-cohort results of MOFA and CMF |
