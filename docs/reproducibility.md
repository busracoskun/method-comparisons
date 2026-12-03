# Reproducibility

This page explains what can be reproduced from the repository alone, what needs private data, and the known reasons a rerun may differ slightly from the saved results.

## Levels of reproduction

| Level | What it needs | How |
|---|---|---|
| Check the summary tables | This repository only | `python code/summaries/summarize_results.py --verify` recomputes every summary in `results/` from the run-level records and stops if any value differs. |
| Redraw the figures | This repository only (except the UMAP figures) | `python code/figures/render_figures.py`; output goes to `build/figures/`. |
| Redraw the UMAP figures | The private coordinate archive | See [UMAP inputs](#umap-inputs). |
| Rerun the experiments | Authorized ADNI and TCGA data, R, and the method packages | `run_benchmark.py`; see the [main README](../README.md#rerun-the-experiments). |

## Inputs and software

The prepared ADNI and TCGA input files are not distributed. Their expected names and contents are listed in the [main README](../README.md#rerun-the-experiments). To use inputs stored elsewhere, set `adni_input_dir` and `tcga_input_dir` in `config/host.local.json` (copied from `config/host.example.json`), so that no tracked file has to be edited.

Software for the figures is in `requirements.txt`. Software for the experiments is in `environment.yml`, `requirements_experiments.txt`, and `config/install.R`. GIPCA and BIDIFAC are not installable packages: `python code/download_external_sources.py --download` fetches their source files from a fixed GitHub commit and checks them against the SHA-256 checksums in `config/external_sources.json`.

## Why a rerun may differ from the saved results

- **Package versions.** The files in `environment/` record the versions installed when the repository code was checked, not a complete record of the versions used for the original runs. `config/install.R` installs some method packages from their current GitHub version, which may since have changed.
- **Random initialization.** All seeds are set in the code (for example, bootstrap replicate *b* uses seed 100 + *b*), but some methods also use internal random states or multithreaded numerical libraries that a seed does not fully control.
- **Method order.** Methods share random-number streams within a run, so running a different subset or order of methods can change the results. The default method lists in `config/default.json` keep the original order.

## Recorded results

The saved results contain a small number of absent records and many recorded fitting failures, both kept as they are:

- **Absent records** are 48 ADNI bootstrap records that were planned but never saved; they are listed in `results/observed_data/missing_bootstrap_records.csv` and are not counted as failures.
- **Failures** are fits that stopped with an error. They are kept as rows with status `failed`. The investigations of the largest groups (GIPCA, BIDIFAC, and GPCCA) are in `results/diagnostics/`.
- A fit counted as **successful** returned a result without an error. The methods do not all report whether their optimization converged, so success does not certify convergence.

## UMAP inputs

Figures 5, 8, S5, S8, and S9 plot individual patients. Their UMAP coordinates are patient-level data and are not included. With the authorized private coordinate archive, they can be redrawn:

```bash
python code/figures/render_figures.py --figure 5 --coordinate-archive /path/to/authorized_archive
```

`code/figures/embeddings.py` lists the files the archive must contain:

- `results/historical_manuscript_figures/tables/observed_UMAP_manifest.csv` and the matching `UMAP_<DATASET>_<METHOD>_<STRATEGY>.csv` files (Figure 5);
- `results/historical_manuscript_figures/cache/`, holding the selected tICA reference and refit UMAPs (Figure 8);
- `supplementary/tables/S1_ADNI_semisynthetic_UMAP.csv` (Figure S8), `S2_TCGA_semisynthetic_UMAP.csv` (Figure S9), and `S3_observed_UMAP.csv` (Figure S5).

Keep the archive outside the public repository. The published figures are in `figures/`.

The scripts that originally produced these coordinates are in `code/figures/patient_visualizations/` (see its [README](../code/figures/patient_visualizations/README.md)). One of them, `select_semisynthetic_examples.py`, needs no private data: it repeats the choice of the tICA repetitions shown in Figure 8 from the saved results and writes its output to `build/patient_visualizations/`. The others need patient-level fits or data. Only load saved model files (`.pkl`, `.rds`) from a trusted source, because loading them can run code.

## What is not included

The repository contains the code and the final reported results. It does not contain the restricted ADNI and TCGA data, any patient-level intermediate files (imputations, fitted models, latent scores, bootstrap memberships), temporary scripts used to manage cluster jobs, or outputs that were superseded during the project.
