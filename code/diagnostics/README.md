# Diagnostics

Follow-up investigations behind statements in the manuscript about fitting failures, feature screening, cohort composition, and run times. None of them changes the benchmark; they only read inputs, saved objects, or saved results. The shareable tables they produced are in `results/diagnostics/`.

## Scripts that run on the saved results

These need nothing beyond the repository and write to `build/`:

| Script | Recomputes |
|---|---|
| `feature_recovery_summary.py` | Feature-recovery summaries quoted in the text, and the numerical checks of Figures S6 and S7 |
| `runtime_summary.py` | Run-time summaries behind Figure 9 and Figure S4 |
| `intnmf_runtime_summary.py` | Run times of the separate intNMF sensitivity analysis |

## Scripts that need private data

Each script's header lists exactly what it needs. Most read the prepared variables saved by an observed-data run (`run_benchmark.py <dataset>-observed --mode prepare`) from `BENCH_PREPARED_DIR` (default `private_outputs/`). Outputs go to `DIAGNOSTIC_OUTPUT_DIR` (default under `private_outputs/diagnostics/`).

| Script | Question it answers |
|---|---|
| `diagnosis_missingness.R` | How strongly is diagnosis associated with modality availability? (the dashed reference lines in Figures 3 and 4) |
| `tcga_cohort_and_features.R` | How is availability distributed across GBM and LGG, and how many features of each modality survived SIS in the saved fits? |
| `tcga_python_features.py` | Do the saved Python (MOFA, CMF) fits use the same features as the R fits? Run after `tcga_cohort_and_features.R`. |
| `tcga_screening.R` | Across all 1,000 TCGA CC_SF bootstrap replicates, how many features of each modality does SIS keep? (RPPA was usually dropped.) |
| `tcga_prepared_inputs.R` | Do the complete-case inputs contain zero-variance or duplicated features, or singular covariance matrices? |
| `tcga_covariance.R` | Which TCGA complete-case features are duplicated or nearly collinear? (This found the identical methylation features RNU5D and RNU5E.) |
| `tcga_covariance_controls.R` | Does removing the duplicates or adding a small ridge make the GPCCA covariance matrices invertible? |
| `gpcca_initialization.R` | At which step does GPCCA fail on TCGA CC_SF, and which change to the input avoids it? |
| [`gipca_bidifac/`](gipca_bidifac/) | Why did GIPCA (ADNI) and BIDIFAC (TCGA) fail on some bootstrap replicates? |

Suggested order for the GPCCA investigation: `tcga_screening.R` (writes the screening replay), then `tcga_covariance.R`, `tcga_covariance_controls.R`, and `gpcca_initialization.R`.
