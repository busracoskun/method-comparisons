# Preprocessing

Reads the prepared ADNI and TCGA input files and combines each dataset's modalities into one patient-by-feature matrix. A patient who is missing an assay keeps a row, with `NA` in all of that assay's columns. Every feature is standardized using its observed values.

These scripts are not run on their own. `code/load_dataset.R` sources the right one when an experiment starts, and the variables they define (listed at the top of each file) are used by everything that follows.

| File | Dataset | Main steps |
|---|---|---|
| `load_prepared_adni.R` | ADNI | Keeps the 500 most variable genes, aligns gene expression and metabolomics on patient ID, labels each patient as a complete case, missing metabolomics, or missing gene expression, and keeps patients with clinical data. |
| `load_prepared_tcga.R` | TCGA | Reads mRNA, methylation, and RPPA (and miRNA if present), checks each file thoroughly, makes duplicated feature names unique, and keeps patients with a disease group. The modality-availability categories come from the clinical file. |

The expected input files are listed in the [main README](../../README.md#rerun-the-experiments). The steps that produced those prepared files from the original ADNI and TCGA downloads were carried out before this pipeline and are not part of this repository.
