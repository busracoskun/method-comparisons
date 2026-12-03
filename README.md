# Multi-omics integration with missing modalities

Code and saved results for **Benchmarking statistical multi-omics integration with missing modalities**.

The study compares 20 methods using ADNI and TCGA. Observed-data analyses compare complete cases, imputation, and direct fitting of incomplete inputs. Semi-synthetic analyses measure recovery after removing a modality under MCAR, MAR, and MNAR.

## Find a file

| Folder | Contents |
|---|---|
| [`code/`](code/) | Data preparation, model fitting, metrics, and plotting scripts |
| [`results/`](results/) | Saved bootstrap records, recovery metrics, and summary tables |
| [`figures/`](figures/) | Main Figures 2–9 and Supplementary Figures S2–S10 (PNG and PDF) |
| [`docs/results_guide.md`](docs/results_guide.md) | Figure-to-script and result-to-source index |
| [`docs/code_guide.md`](docs/code_guide.md) | Short guide to the analysis code |
| [`docs/settings.md`](docs/settings.md) | Current defaults and settings that can be changed |

## Regenerate figures and tables

With Python 3.11 or newer:

```bash
python -m pip install -r requirements.txt
python code/figures/render_figures.py
python code/summaries/summarize_results.py --verify
```

Figure exports are written as 400 dpi PNG and PDF files in `build/figures/`. Use `--figure 2` to generate the observed modality-missingness figure, or `--figure s4` to generate the supplementary semi-synthetic runtime figure.

Figures 5, 8, S5, S8, and S9 need a **private, authorized coordinate archive**. Their published images are included, but patient-level coordinates are not. See [UMAP inputs](docs/reproducibility.md#umap-inputs).

## Rerun the experiments

The original ADNI and TCGA inputs are **not included**. Put authorized prepared inputs in `data/` or configure private paths in `config/host.local.json`.

| Expected file | Data |
|---|---|
| `data/adni/rnaseq.csv` (or `.csv.gz`) | Gene expression; `RID` and numeric features |
| `data/adni/meta.csv` | Metabolomics; `RID` and numeric features |
| `data/adni/clin.csv` | Diagnosis and MMSE by `RID` |
| `data/tcga/irsem_fs.csv` | mRNA expression |
| `data/tcga/imeth_fs.csv` | DNA methylation |
| `data/tcga/irppa_fs.csv` | RPPA |
| `data/tcga/clin_common.csv` | Disease group, Karnofsky score, and missingness category |

Each assay matrix has patients in rows and features in columns. Missing values are coded as `NA`. Use the prepared inputs described in [reproducibility](docs/reproducibility.md).

Install experiment dependencies with `environment.yml` and `config/install.R`. Check inputs before running an experiment:

```bash
python run_benchmark.py adni-observed --mode bootstrap --count 1 --check
python run_benchmark.py adni-observed --mode bootstrap --count 1
python run_benchmark.py tcga-semisynthetic --mode ground_truth
python run_benchmark.py tcga-semisynthetic --task 1
```

See [reproducibility](docs/reproducibility.md) for setup and limitations.

The current run defaults are listed in [settings](docs/settings.md). Use command-line options for one run, `config/host.local.json` for private machine-specific paths, or a separate JSON file with `--config` for reusable overrides.

## Data and reuse

Patient-level datasets, imputations, model objects, latent scores, and bootstrap membership are excluded. The `results/` folder contains shareable run-level metrics and summary data.
