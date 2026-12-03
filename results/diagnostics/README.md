# Diagnostic results

Supporting tables behind specific statements in the manuscript: cohort composition, feature screening, fitting failures, and run times. The scripts that produce them are in [`code/diagnostics/`](../../code/diagnostics/). Column names are explained in the [results glossary](../README.md#column-glossary).

## Cohort composition and modality availability

| File | Contents |
|---|---|
| `diagnosis_distributions.csv` | Diagnosis counts and percentages in the full cohort and in the complete cases (shows the LGG enrichment of the TCGA complete cases) |
| `diagnosis_by_missingness_counts.csv` | Cross-tabulation of diagnosis and modality-availability category |
| `diagnosis_missingness_indices.csv` | Rand and adjusted Rand index between diagnosis and availability category, with the underlying pair counts |
| `missingness_category_definitions.csv` | What each saved availability label means (TCGA labels name the modalities that are present) and how many patients have it |
| `tcga_marginal_missingness.csv` | Percentage of TCGA patients missing each modality, and of complete cases |
| `tcga_missingness_by_diagnosis.csv` | TCGA availability patterns split by GBM and LGG |

## Feature screening (SIS) under CC_SF and MI_SF

| File | Contents |
|---|---|
| `cc_sf_selection_summary.csv` | Across the 1,000 TCGA CC_SF bootstrap screens: features kept per modality, and how often a modality kept none (RPPA in 838 of 1,000) |
| `cc_sf_saved_reconstruction_feature_counts.csv` | The same counts for each bootstrap replicate |
| `full_fit_selection_summary.csv` | Features kept per modality in the saved full-cohort CC_SF and MI_SF fits, for the R and Python implementations |

## Fitting failures

| File | Contents |
|---|---|
| `fitting_reliability_plotted_values.csv` | Successful and attempted fits per dataset, method, and strategy, as drawn in Figure S3 |
| `reliability_all_methods_datasets_strategies.csv` | Full reliability table: planned, recorded, absent, fully successful, partial, and failed records |
| `gipca_bidifac_*.csv` (9 files) | Investigation of the GIPCA (ADNI) and BIDIFAC (TCGA) failures under NA: record validation, failure counts and error signatures, feature support in the bootstrap inputs, and how failures relate to input properties |
| `gipca_bidifac_targeted_diagnostics.json` | Outcome of the targeted attempts to reproduce selected GIPCA and BIDIFAC failures |
| `gpcca_*.csv` (8 files) | Investigation of the GPCCA failures under TCGA CC_SF: duplicated and highly correlated methylation features (RNU5D and RNU5E are identical), covariance rank and invertibility, controls with duplicates removed or a ridge added, and how many RPPA features were retained |
| `gpcca_diagnostic_validation.json` | Summary confirming that all 1,000 GPCCA CC_SF records failed with the same error, and that the diagnostics fitted no new models |

## Recovery summaries quoted in the text

| File | Contents |
|---|---|
| `pooled_recovery_summary.csv` | Recovery means pooled by rate, modality, mechanism, or method and modality, computed from finite values of successful repetitions (for example, mean RV at 20% versus 70% missingness) |
| `recovery_by_mechanism.csv` | Recovery metrics per method, modality, rate, and mechanism, with 2.5th and 97.5th percentiles |
| `feature_recovery_summary.csv` | Feature-ranking and patient-level recovery per method, modality, and rate |
| `feature_recovery_20_vs_70.csv` | The change in each recovery metric from 20% to 70% missingness |
| `feature_recovery_numerical_verification.csv` | Check that every value in Figures S6 and S7 matches its recomputation (`passed` column) |

## Run times

| File | Contents |
|---|---|
| `observed_runtime_summary.csv` | Median and interquartile range of observed-data fitting time per dataset, method, and strategy, with coverage notes (Figure 9) |
| `failed_partial_record_times.csv` | Times of failed and partially successful records, which are excluded from Figure 9 |
| `semisynthetic_runtime_summary.csv` | Semi-synthetic refitting time per method and condition (Figure S4) |
| `semisynthetic_runtime_by_mechanism.csv` | The same, split by mechanism |
| `scenario_imputation_summary.csv` | Time spent on missForest imputation in the semi-synthetic tasks |
| `intnmf_sensitivity_runtime_summary.csv` | Fitting times of the intNMF sensitivity analysis |
