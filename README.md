# Benchmarking classical multi-omics integration with missing modalities

This repository holds the code, saved results, and figures for the manuscript **"Benchmarking classical multi-omics integration approaches with missing modalities."**

The study compares 20 classical multi-omics integration methods on two patient cohorts: the Alzheimer's Disease Neuroimaging Initiative (ADNI; gene expression and metabolomics) and The Cancer Genome Atlas glioma cohorts (TCGA; mRNA, DNA methylation, and protein). In both cohorts, some patients are missing an entire assay. Two analyses address this:

- **Observed-data analysis.** Each method is fitted to the real, incomplete cohorts under three strategies for handling the missing assays. Bootstrap resampling then measures how well the resulting patient representations align with diagnosis, a clinical score, and assay availability.
- **Semi-synthetic analysis.** Starting from patients who have every assay, one assay is deliberately removed for 20% or 70% of patients, under three missingness mechanisms. Each method is refitted, and the analysis measures how much of its original, complete-data representation it recovers.

## What you can do with this repository

| Goal | Needs private data? | Where to start |
|---|---|---|
| Look up a number or a figure from the manuscript | No | [docs/results_guide.md](docs/results_guide.md) |
| Browse the saved results | No | [results/README.md](results/README.md) |
| Redraw the figures and recheck the summary tables | No | [Redraw the figures](#redraw-the-figures-and-recheck-the-tables) below |
| Read or reuse the method code | No | [code/README.md](code/README.md) |
| Rerun the experiments | Yes: authorized ADNI and TCGA data | [Rerun the experiments](#rerun-the-experiments) below |

## Repository map

```
README.md                  This file
run_benchmark.py           The single entry point for rerunning any experiment
project_paths.py           Helpers that locate the project and read its configuration
code/                      All analysis, summary, figure, and diagnostic scripts     -> code/README.md
results/                   Saved results: run-level records and summary tables       -> results/README.md
figures/                   The manuscript figures as PNG and PDF                     -> figures/README.md
docs/                      Guides: manuscript-to-file index, settings, reproducibility -> docs/README.md
config/                    Run settings and installation script                     -> config/README.md
environment/               Package versions recorded when the code was checked      -> environment/README.md
environment.yml            Conda environment for rerunning the experiments
requirements.txt           Python packages for redrawing figures (small)
requirements_experiments.txt  Python packages for rerunning the experiments
```

Two folders are created when you run things and are not part of the repository: `build/` (redrawn figures and recalculated tables) and `private_outputs/` (outputs of experiment runs, which can contain patient-level data). Both are listed in `.gitignore`.

## Key terms

| Term | Meaning |
|---|---|
| Modality | One type of molecular measurement (one assay), such as gene expression or DNA methylation. |
| Block missingness | A patient has no measurements at all for one modality. |
| **NA** strategy | Fit the incomplete data directly. Only methods that can handle missing blocks are run (9 of the 20). |
| **CC_SF** strategy | Keep only complete cases (patients with every modality), then select features by supervised screening. |
| **MI_SF** strategy | Fill in the missing modalities five times with missForest (multiple imputation), then select features by supervised screening. |
| SIS | Sure independence screening: the supervised feature selection used by CC_SF and MI_SF (outcome: AD versus other diagnoses in ADNI, GBM versus LGG in TCGA). |
| MCAR, MAR, MNAR | Missing completely at random, missing at random (depends on the remaining modalities), and missing not at random (depends on the removed modality itself). |
| Reference fit | In the semi-synthetic analysis, a method's fit to the complete data, which its later refits are compared with. |
| RV coefficient | A similarity between two sets of patient scores (1 = the same configuration). |

The [results README](results/README.md#column-glossary) explains every metric and column name used in the result tables.

## Redraw the figures and recheck the tables

The saved results in `results/` are enough for this; no patient data are needed. With Python 3.11 or newer:

```bash
python -m pip install -r requirements.txt
python code/figures/render_figures.py                  # all figures -> build/figures/
python code/summaries/summarize_results.py --verify    # recompute the summary tables and compare them with results/
```

`render_figures.py --figure 6` draws a single figure (use `s4` for a supplementary figure). Figures are written to `build/figures/` as 400 dpi PNG and PDF, so the published copies in `figures/` are never overwritten.

Figures 5, 8, S5, S8, and S9 plot individual patients (UMAP embeddings). Their patient-level coordinates are not shared, so these five figures can only be redrawn with the authorized private coordinate archive ([details](docs/reproducibility.md#umap-inputs)). The published images are included in `figures/`.

## Rerun the experiments

Rerunning needs authorized access to the ADNI and TCGA data, R 4.5 with the method packages, and considerable computing time; the manuscript used 1,000 bootstrap replicates and 600 semi-synthetic tasks per dataset. The steps are:

1. **Install the software.** Create the Conda environment from `environment.yml`, run `Rscript --vanilla config/install.R` for the R packages, and run `python code/download_external_sources.py --download` for the GIPCA and BIDIFAC source files.
2. **Provide the data.** Put the prepared input files in `data/adni/` and `data/tcga/`, or point to another location in `config/host.local.json` (see [config/README.md](config/README.md)). The expected files are listed below.
3. **Check, then run.** `run_benchmark.py` validates the setup with `--check` before anything is fitted.

```bash
python run_benchmark.py adni-observed --mode bootstrap --count 1 --check    # check paths and inputs only
python run_benchmark.py adni-observed --mode bootstrap --count 1            # one bootstrap replicate
python run_benchmark.py tcga-semisynthetic --mode ground_truth              # reference fits
python run_benchmark.py tcga-semisynthetic --task 1                         # one of the 600 tasks
```

Every option and default is described in [docs/settings.md](docs/settings.md); known limits to exact reproduction are in [docs/reproducibility.md](docs/reproducibility.md).

**Expected input files.** Each assay file has patients in rows, a patient identifier in the first column, and one numeric column per feature. Missing values are coded as `NA`.

| File | Contents |
|---|---|
| `data/adni/rnaseq.csv` (or `.csv.gz`) | Gene expression, with the patient identifier `RID` |
| `data/adni/meta.csv` | Metabolomics, with `RID` |
| `data/adni/clin.csv` | Diagnosis and MMSE score, by `RID` |
| `data/tcga/irsem_fs.csv` | mRNA expression |
| `data/tcga/imeth_fs.csv` | DNA methylation |
| `data/tcga/irppa_fs.csv` | Reverse-phase protein array (RPPA) |
| `data/tcga/clin_common.csv` | Disease group, Karnofsky performance score, and missingness category |

## Data availability

The ADNI and TCGA data are not included and must be obtained from their providers under their data-use terms. For the same reason, the repository contains no patient-level information: no input data, imputations, fitted models, latent scores, UMAP coordinates, or bootstrap memberships. The `results/` folder contains only run-level metrics and summaries, which do not identify individual patients.
