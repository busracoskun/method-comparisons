# Results

The saved results of the manuscript analyses: run-level records and the summary tables computed from them. Everything here is aggregate. No file identifies individual patients.

| Folder | Contents |
|---|---|
| [`observed_data/`](observed_data/) | Bootstrap and full-cohort results of the observed-data analysis (clinical alignment, fit success, run times) |
| [`semi_synthetic/`](semi_synthetic/) | Recovery results of the semi-synthetic analysis, including the separate intNMF sensitivity analysis |
| [`diagnostics/`](diagnostics/) | Supporting checks: cohort composition, feature screening, fitting failures, run-time summaries |

Each folder's README describes every file in it. To go the other way, from a figure or a number in the manuscript to the file behind it, use [docs/results_guide.md](../docs/results_guide.md).

## How the files relate to each other

Most results exist at several levels of detail, from the raw run output to the values drawn in a figure:

1. **Raw run outputs**, exactly as the experiment scripts wrote them, for example `observed_data/adni_bootstrap_results.csv` and `semi_synthetic/adni_semi_synthetic_results.csv`.
2. **Run-level records**: the same runs in one tidy table per analysis, with one row per method, strategy or condition, and replicate or repetition. Examples are `observed_data/bootstrap_metrics_by_replicate.csv` and `semi_synthetic/recovery_metrics_by_repetition.csv`.
3. **Summaries**: mean, median, and 2.5th and 97.5th percentiles over replicates, for example `observed_data/bootstrap_metric_summary.csv`. `code/summaries/summarize_results.py --verify` recomputes these from level 2 and confirms they match.
4. **Plotted values**: the exact numbers drawn in a figure. Their file names end in `_plotted_values.csv` or `_plotted_summary.csv`.

## Conventions

- **Missing values** are empty cells. The text `NA` is not a missing value: it is the name of the direct-fitting strategy. Read the files with `keep_default_na=False` in pandas (as the repository's scripts do), or `NA` will be misread as missing.
- **Failed fits** are kept as rows with `status` = `failed` and empty metrics. They are never counted as zero performance. Under MI_SF, a replicate is `partial` when some of its five imputed-data fits succeeded and others failed; its metrics average the successful fits.
- **Absent records** are replicates that were planned but have no saved record (48 ADNI bootstrap records; see `observed_data/missing_bootstrap_records.csv`). They are reported separately and are not counted as failures.
- **Dataset names** appear as `adni`/`tcga` or `ADNI`/`TCGA` depending on the file.

## Column glossary

### Identifiers

| Column | Meaning |
|---|---|
| `dataset` | `adni` or `tcga` |
| `model` | Method name in lower case (for example `mofa`, `block_pls`, `tica`) |
| `style` or `strategy` | Missing-data strategy: `NA`, `CC_SF`, or `MI_SF` |
| `boot` | Bootstrap replicate number (1-1,000); `0` marks a full-cohort fit |
| `imp` | Imputation number (1-5) under MI_SF |
| `task_id`, `condition_id`, `repetition` | Semi-synthetic task (1-600), condition (mechanism and rate), and repetition (1-100) |
| `dropped_modality` or `modality` | The modality removed in a semi-synthetic task: `gene` or `meta` (ADNI); `mrna`, `methylation`, or `rppa` (TCGA) |
| `mechanism` | `MCAR`, `MAR`, or `MNAR` |
| `target_rate`, `realized_rate` | Intended and actual fraction of patients whose modality was removed (0.2 or 0.7 intended) |

### Fit status and timing

| Column | Meaning |
|---|---|
| `status` | `success`, `partial` (MI_SF only), `failed`, or, in semi-synthetic files, `baseline_failed` (the reference fit itself failed, so nothing could be compared) |
| `n_attempted`, `n_successful`, `n_failed` | Number of fits behind the record (5 under MI_SF, otherwise 1) |
| `error_message` | The error raised by a failed fit |
| `elapsed_seconds`, `fit_elapsed_seconds`, `imputation_elapsed_seconds` | Wall-clock time of fitting and evaluation, of a single refit, or of the imputation |

### Observed-data metrics

The suffix tells you what the patient clusters are compared with: `_diag` means diagnosis (or disease group in TCGA), `_miss` means the modality-availability category. Clusters come from k-means on the latent scores, with as many clusters as there are categories.

| Column | Meaning | Better when |
|---|---|---|
| `rand_diag`, `rand_miss` | Rand index between clusters and categories | Higher |
| `ari_diag`, `ari_miss` | Adjusted Rand index (corrected for chance agreement) | Higher |
| `chi_diag`, `chi_miss` | Calinski-Harabasz index (cluster separation) | Higher |
| `db_diag`, `db_miss` | Davies-Bouldin index (cluster compactness) | Lower |
| `pve_diag`, `pve_miss` | Proportion of the data's variance explained by the low-rank reconstruction from scores and loadings; empty for methods without feature loadings, such as NEMO | Higher |
| `R2` | In-sample R² of the clinical score (MMSE in ADNI, Karnofsky score in TCGA) regressed on the latent components | Higher |

Clustering by availability (`_miss`) is undefined under CC_SF, because every complete case has the same category; those cells are empty.

### Semi-synthetic recovery metrics

Each refit is compared with the same method's reference fit on the complete data.

| Column | Meaning | Better when |
|---|---|---|
| `rv` | RV coefficient between reference and refitted patient scores | Higher (max 1) |
| `gw` | Gromov-Wasserstein distance between the two patient-distance matrices | Lower |
| `rv_W` | RV coefficient between reference and refitted feature loadings | Higher |
| `wgene_rankcor` | Spearman correlation of feature rankings (features ranked by the size of their loadings) | Higher |
| `wgene_jaccard` | Overlap (Jaccard index) of the 50 top-ranked features | Higher |
| `recon_cor` | Correlation between reference and refitted low-rank reconstructions of the data | Higher |
| `recon_relerr_full` | Relative error between the two reconstructions (Frobenius norm), over all features | Lower |
| `recon_relerr_<modality>` | The same, for one modality only | Lower |

Feature-level and reconstruction metrics need feature loadings. For CIA and tICA these are approximations (see the comments on those methods in `code/methods/adni.R`), so their feature-level results should be read with that in mind.

### Summary statistics

| Column | Meaning |
|---|---|
| `recorded_records`, `successful_records` | Records in the group, and those with at least one successful fit |
| `n` | Number of finite values summarized |
| `mean`, `median` | Mean and median over those values |
| `low`, `high` (or `p025`, `p975`) | Empirical 2.5th and 97.5th percentiles |
| `q25_seconds`, `q75_seconds` | Interquartile range of run times |

### Modality-availability categories

ADNI categories are `CC` (both assays), `missing_meta`, and `missing_gene`. In TCGA, the categories are taken from the clinical file and **name the modalities that are present**, not the missing ones. For example, `RNAseq` means only mRNA was measured, and `Methyl RPPA` means mRNA is missing. `diagnostics/missingness_category_definitions.csv` translates every category.
