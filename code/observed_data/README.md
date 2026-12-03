# Observed-data analysis

Fits every method to the real, incomplete cohorts under three strategies, and records how well each resulting patient representation aligns with diagnosis, a continuous clinical score (MMSE in ADNI, Karnofsky score in TCGA), and modality availability.

| Strategy | Input | Methods |
|---|---|---|
| NA | The incomplete matrix as it is | The 9 methods that can fit missing blocks |
| CC_SF | Complete cases, then SIS feature screening against diagnosis | All methods |
| MI_SF | Five missForest imputations, then SIS on each, keeping features chosen in at least 4 of 5 | All methods |

Two modes are available. In **bootstrap** mode, patients are resampled with replacement (replicate *b* uses seed 100 + *b*) and SIS is repeated inside each replicate; the manuscript used 1,000 replicates. In **full** mode, each method is fitted once to the whole cohort.

All scripts here are launched by `run_benchmark.py` (pipelines `adni-observed` and `tcga-observed`), never directly.

## Files

| File | Language | Role |
|---|---|---|
| `prepare_adni.R`, `prepare_tcga.R` | R | Build and cache the NA, CC_SF, and MI_SF input matrices. Sourced by `load_dataset()`. |
| `run_observed_benchmark.R` | R | Fits the 18 R methods (bootstrap, full, or prepare-only mode). Always runs first, because it also prepares the inputs the Python scripts reuse. |
| `run_adni_mofa_cmf_bootstrap.py` | Python | MOFA and CMF on one ADNI bootstrap replicate, using the same patients as the R methods. |
| `run_adni_mofa_cmf_full_cohort.py` | Python | MOFA and CMF on the full ADNI cohort, saving each fit. |
| `run_tcga_mofa_cmf.py` | Python | MOFA and CMF on TCGA (bootstrap or full cohort). |
| `evaluate_saved_adni_fits.R` | R | Re-scores saved ADNI full-cohort fits without refitting, recording undefined metrics (such as availability clustering under CC_SF) instead of failing. |

## Outputs

Everything is written under `<output_dir>/<dataset>/` (default `private_outputs/`): cached inputs in `variables/`, R results in `bootstrap_r/` or `full_r/`, Python results in `results_boot_python/`, `bootstrap_python/`, or `full_python/`, and saved fits in `fits/` and `fits_python/`. `code/summaries/combine_run_outputs.py` gathers the per-chunk files into one table. The saved results from the manuscript are in `results/observed_data/`.
