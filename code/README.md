# Code

All analysis code lives here, grouped by stage. Experiments are never started from these scripts directly: `run_benchmark.py` in the repository root sets up the paths and launches the right scripts in the right order. Summary, figure, and diagnostic scripts are run directly.

## Folders

| Folder | What it does | Needs private data? |
|---|---|---|
| [`preprocessing/`](preprocessing/) | Reads the ADNI and TCGA input files and aligns the modalities into one patient-by-feature matrix | Yes |
| [`observed_data/`](observed_data/) | The observed-data analysis: builds the NA, CC_SF, and MI_SF inputs and fits every method on bootstrap replicates or the full cohort | Yes |
| [`semi_synthetic/`](semi_synthetic/) | The semi-synthetic analysis: removes a modality, imputes it, refits, and measures recovery | Yes |
| [`methods/`](methods/) | The 20 method wrappers, the evaluation metrics, and the bootstrap code used by both analyses | (library code) |
| [`summaries/`](summaries/) | Recomputes the summary tables in `results/` and combines the outputs of new runs | No |
| [`figures/`](figures/) | Draws the manuscript figures from `results/` | No, except the five UMAP figures |
| [`diagnostics/`](diagnostics/) | Investigations of fitting failures, feature screening, and run times | Mostly yes |

Two files sit at the top of this folder because every stage uses them:

- `load_dataset.R` is sourced first by every R analysis script. It loads one dataset and all the method code into a single R environment.
- `download_external_sources.py` fetches the GIPCA and BIDIFAC source files, which are not installable packages, and verifies their checksums.

Each folder has its own README that lists its files.

## How an experiment runs

```
run_benchmark.py  (reads config/, sets environment variables)
 ├─ observed data (adni-observed, tcga-observed)
 │   ├─ observed_data/run_observed_benchmark.R      18 R methods
 │   │    └─ load_dataset.R → preprocessing/load_prepared_<dataset>.R
 │   │                      → observed_data/prepare_<dataset>.R     (NA, CC_SF, MI_SF inputs)
 │   │                      → methods/shared.R + methods/<dataset>.R
 │   └─ observed_data/run_*_mofa_cmf*.py            MOFA and CMF (Python)
 │        └─ methods/mofa_cmf.py (+ methods/mofa_cmf_tcga.py for TCGA)
 └─ semi-synthetic (adni-semisynthetic, tcga-semisynthetic)
     ├─ semi_synthetic/run_recovery_benchmark.R     R methods
     │    └─ semi_synthetic/modality_loss_and_recovery.R
     └─ semi_synthetic/run_mofa_cmf_recovery.py     MOFA and CMF
          └─ reuses modality_loss_and_recovery.R through rpy2
```

The analysis scripts take no command-line arguments. `run_benchmark.py` passes everything they need (input folders, output folder, method list, bootstrap range, mode) through environment variables. Started any other way, the scripts stop with an error, because these variables are missing.

## Design choices worth knowing

- **One method file per dataset.** `methods/adni.R` and `methods/tcga.R` repeat much of the same structure. They are kept separate, rather than merged, so that each reproduces exactly the code that produced its dataset's results.
- **R and Python share random numbers.** MOFA and CMF run in Python, but their k-means clustering, SIS screening, missForest imputation, and bootstrap resampling are done in R (through rpy2) with the same seeds as the R methods. Every method therefore sees the same bootstrap samples and the same imputed data.
- **Failures are recorded, not hidden.** When a method fails on a replicate, the error is stored as a row with status `failed` and the remaining methods continue. Failed fits are never counted as zero performance and are never silently refitted.
- **Settings stay in one place.** Run settings come from `config/default.json` (see [docs/settings.md](../docs/settings.md)). Constants inside the scripts reproduce the manuscript design and should not be edited for an ordinary run.

## Finding a specific piece of code

| Looking for | Location |
|---|---|
| How the inputs are read and standardized | `preprocessing/load_prepared_adni.R`, `load_prepared_tcga.R` |
| How the NA, CC_SF, and MI_SF inputs are built | `observed_data/prepare_adni.R`, `prepare_tcga.R` |
| The settings of a particular method | the method's entry in `run_model()` in `methods/adni.R` or `methods/tcga.R`; MOFA and CMF in `fit_mofa()` and `fit_cmf()` in `methods/mofa_cmf.py` |
| Clustering and regression metrics | `score_clusters()` and `score_regression()` in `methods/adni.R`, `tcga.R`, and `mofa_cmf.py` |
| How a bootstrap replicate is drawn | `bootstrap_pipe_parallel()` in `methods/adni.R` and `tcga.R` |
| How missingness is generated (MCAR, MAR, MNAR) | `make_missing()` in `semi_synthetic/modality_loss_and_recovery.R` |
| Recovery metrics (RV, Gromov-Wasserstein, feature ranks, reconstruction) | `latent_metrics()` in `semi_synthetic/modality_loss_and_recovery.R` |
| Which saved file a figure or number comes from | [docs/results_guide.md](../docs/results_guide.md) |
