# Load and align the prepared ADNI inputs: gene expression, metabolomics, and clinical data.
#
# Sourced by load_dataset() (code/load_dataset.R), not run on its own. Reads three files from
# ADNI_INPUT_DIR, each with patients in rows and an RID identifier in the first column:
#   rnaseq.csv  gene expression     meta.csv  metabolomics     clin.csv  diagnosis and MMSE
#
# Defines, for the patients who have clinical data:
#   X_stand            patients x features matrix of both modalities, standardized; a patient
#                      without one assay has NA in all of that assay's columns
#   layer_vec          the modality ("gene" or "meta") of each column of X_stand
#   diag_labels        diagnosis of each patient
#   mmse_vec           MMSE score of each patient
#   missingness_label  "CC" (both assays), "missing_meta", or "missing_gene"
#   common_ids         patients with both assays (the complete cases)

# Read the three input files and index each by patient ID
path <- ADNI_INPUT_DIR

imeta_raw <- read.csv(input_file(path, "meta.csv"))
igene_raw <- read.csv(input_file(path, "rnaseq.csv"))
clin <- read.csv(input_file(path, "clin.csv"))
clin <- as.data.frame(clin)

rownames(clin) <- clin$RID
rownames(imeta_raw) <- imeta_raw$RID
rownames(igene_raw) <- igene_raw$RID

imeta_raw <- imeta_raw[, -1, drop = FALSE]
igene_raw <- igene_raw[, -1, drop = FALSE]

# Keep the 500 gene-expression features with the highest variance
gene_vars <- matrixStats::colVars(as.matrix(igene_raw))
igene_raw <- igene_raw[, names(sort(gene_vars, decreasing = TRUE))[1:500], drop = FALSE]

# Align the two assays on the union of patients, so that a patient missing one assay is kept
# with a row of NA values for it
ids_gene <- rownames(igene_raw)
ids_meta <- rownames(imeta_raw)
all_ids <- Reduce(union, list(ids_gene, ids_meta))

igene <- igene_raw[match(all_ids, ids_gene), , drop = FALSE]
imeta <- imeta_raw[match(all_ids, ids_meta), , drop = FALSE]

rownames(igene) <- all_ids
rownames(imeta) <- all_ids

# Combine both assays and standardize every feature using its observed values
X_all <- cbind(igene, imeta)
X_stand <- scale(X_all)

layer_vec <- setNames(c(rep("gene", ncol(igene)), rep("meta", ncol(imeta))), colnames(X_stand))

# Clinical outcomes for patients who appear in the clinical file
ids_with_clin <- intersect(all_ids, rownames(clin))

diag_labels <- factor(clin[ids_with_clin, "diagnosis"], exclude = NULL)
names(diag_labels) <- ids_with_clin
mmse_vec <- setNames(clin[ids_with_clin, "MMSE"], ids_with_clin)

# Label each patient by which assays were measured
missingness_label <- rep(NA_character_, length(all_ids))
names(missingness_label) <- all_ids

missingness_label[intersect(ids_gene, ids_meta)] <- "CC"
missingness_label[setdiff(ids_gene, ids_meta)] <- "missing_meta"
missingness_label[setdiff(ids_meta, ids_gene)] <- "missing_gene"
missingness_label <- factor(missingness_label, levels = c("CC", "missing_meta", "missing_gene"))

# Keep only patients with clinical data, so every analysed patient can be scored
ids_score <- intersect(names(diag_labels), names(missingness_label))

X_stand <- X_stand[ids_score, , drop = FALSE]
missingness_label <- missingness_label[ids_score]
diag_labels <- diag_labels[ids_score]
mmse_vec <- mmse_vec[ids_score]

# Complete cases: patients with both assays and clinical data
common_ids <- intersect(intersect(ids_gene, ids_meta), ids_score)
