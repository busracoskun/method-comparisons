# GIPCA and BIDIFAC failure diagnostics

GIPCA completed only 472 of 1,000 ADNI bootstrap replicates under the NA strategy, and BIDIFAC 639 of 1,000 TCGA replicates. These scripts investigate why. They reproduce selected failures and check the bootstrap inputs; the fitting settings are the same as in the benchmark, and no benchmark script is run.

All scripts need the private **original analysis folder**, the directory where the experiments were first run, given in `BENCH_ARCHIVE_DIR`. They read its `variables/` folder, its bootstrap result files, and its copy of the BIDIFAC source (`vendor/bidifac/BIDIFAC.R`).

## Settings

| Environment variable | Meaning |
|---|---|
| `BENCH_ARCHIVE_DIR` | The original analysis folder (required) |
| `DIAGNOSTIC_OUTPUT_DIR` | Output folder; default `private_outputs/diagnostics/gipca_bidifac` (ignored by Git) |
| `GIPCA_SOURCE_DIR`, `BIDIFAC_FILE` | Optional locations of the GIPCA and BIDIFAC source files |

## Scripts

| Script | What it does |
|---|---|
| `bootstrap_input_checks.R` | Checks each replicate's input: distinct patients, entirely missing rows and columns, observed patients per modality |
| `distinct_observation_support.R` | Counts distinct observed patients per feature, overall and per replicate |
| `fit_status_audit.py` | Validates the saved fit records and summarizes the failures; run after the two scripts above, whose outputs it reads |
| `gipca_failure_reproduction.R` | Reproduces GIPCA failures on selected ADNI replicates |
| `gipca_aliased_regression_trace.R` | Traces the regressions inside GIPCA that have too few observations to estimate every coefficient |
| `bidifac_failure_probe.R` | Locates the failing SVD call inside BIDIFAC |
| `representative_matrix_ranks.R` | Rank of each complete-case block in a few representative replicates |

Outputs are split into `private/` (may contain patient-level records; keep local) and `public/` (aggregate counts only). The public outputs are the files `results/diagnostics/gipca_bidifac_*`.
