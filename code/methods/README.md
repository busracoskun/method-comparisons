# Methods

The method wrappers, evaluation metrics, and bootstrap code shared by both analyses. These files are libraries: they define functions and are loaded by the analysis scripts, never run on their own.

| File | Language | Contents |
|---|---|---|
| `adni.R` | R | The 18 R method wrappers for ADNI (`run_model()`), the bootstrap driver, the clustering and regression metrics, SIS screening, and `run_complete()`, which fits a list of methods and records failures. Starts with a table of contents. |
| `tcga.R` | R | The TCGA counterpart of `adni.R`, extended to three modalities and with stricter input checks. |
| `shared.R` | R | Helpers used by both: loading the GIPCA source, saving fitted models, and applying methods to the NA and MI_SF inputs. |
| `mofa_cmf.py` | Python | MOFA and CMF: model wrappers, metrics, and bootstrap code, written to match `adni.R`. |
| `mofa_cmf_tcga.py` | Python | Replaces the ADNI data loader, SIS screening, and imputation in `mofa_cmf.py` with TCGA versions. |

## The 20 methods

| Group | Methods | Where |
|---|---|---|
| Shared latent factor models | MOFA, GFA, iCluster, FABIA | MOFA in `mofa_cmf.py`; others in `adni.R` / `tcga.R` |
| Multiblock component methods | RGCCA, sGCCA, block PLS, O2PLS, GPCCA | `adni.R` / `tcga.R` |
| Co-inertia methods | CIA, MCIA | `adni.R` / `tcga.R` |
| Joint-and-individual methods | JIVE, GIPCA, BIDIFAC, BSF, SLIDE | `adni.R` / `tcga.R` |
| Matrix factorization | intNMF, CMF | CMF in `mofa_cmf.py`; intNMF in `adni.R` / `tcga.R` |
| Tensor decomposition | tICA | `adni.R` / `tcga.R` |
| Similarity network | NEMO | `adni.R` / `tcga.R` |

Each method's settings are written next to its entry in `run_model()` (or in `fit_mofa()` and `fit_cmf()`), with a comment explaining any choice that departs from the package defaults. Every method is asked for three latent factors. CIA and O2PLS accept only two modalities, so they are not run on the three-modality TCGA data. [docs/method_configurations.csv](../../docs/method_configurations.csv) lists each method's language, whether it can fit incomplete data, and its code location.

GIPCA and BIDIFAC are not installable packages; their source files are fetched by `code/download_external_sources.py`.
