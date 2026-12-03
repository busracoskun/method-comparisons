# Build the ADNI input matrices for the three observed-data strategies.
#
# Sourced by load_dataset(..., observed = TRUE) right after load_prepared_adni.R; it is not run on
# its own. The three strategies compared in the observed-data analysis are:
#   NA     the incomplete matrix as it is, for methods that can fit missing blocks directly
#   CC_SF  complete cases only, then supervised feature screening (SIS) against diagnosis
#   MI_SF  five missForest imputations of the incomplete matrix (the screening happens later,
#          inside each bootstrap replicate)
#
# The full-cohort SIS selection and the imputations are slow, so they are saved to VARIABLE_DIR and
# reused on later runs. A copy in CACHE_INPUT_DIR is used first if present. Everything the methods
# need is finally saved together as <output>/variables/analysis_variables.rds.

# Drop features that have no observed value at all
all_na_cols <- which(colSums(!is.na(X_stand)) == 0)
if (length(all_na_cols)) {
  X_stand <- X_stand[, -all_na_cols, drop = FALSE]
  layer_vec <- layer_vec[colnames(X_stand)]
}

# Folder for the cached and saved variables
var_dir <- VARIABLE_DIR
dir.create(var_dir, showWarnings = FALSE, recursive = TRUE)

# NA strategy: the incomplete matrix as it is -----------------------------------------------------
X_na <- X_stand
lv_na <- layer_vec[colnames(X_na)]

# CC_SF strategy: complete cases, then feature screening ------------------------------------------

# Keep patients with both assays, then drop any feature still missing among them
ids_cc <- intersect(intersect(ids_gene, ids_meta), rownames(X_na))
X_cc <- X_na[ids_cc, , drop = FALSE]
X_cc <- X_cc[, colSums(is.na(X_cc)) == 0, drop = FALSE]
lv_cc <- layer_vec[colnames(X_cc)]

# SIS feature screening on the full complete-case cohort (reused from the cache when present)
feats_cc_file <- cache_file("feats_cc_full.rds")
if (file.exists(feats_cc_file)) {
  cat("Loading saved feats_cc from:", feats_cc_file, "\n")
  feats_cc <- readRDS(feats_cc_file)
} else {
  cat("Computing feats_cc and saving to:", feats_cc_file, "\n")
  feats_cc <- sel_SIS(X_cc, diag_labels[rownames(X_cc)])
  saveRDS(feats_cc, file.path(var_dir, basename(feats_cc_file)))
}

X_cc_sf <- X_cc[, feats_cc, drop = FALSE]
lv_cc_sf <- lv_cc[feats_cc]

# MI_SF strategy: multiple imputation -------------------------------------------------------------

# Five missForest imputations; imputation m uses the random seed imp_seed + m
M <- 5L
imp_seed <- 10L

# Reuse the cached imputations when present, otherwise compute and save them
imp_list_file <- cache_file(paste0("imp_list_M", M, "_seed", imp_seed, ".rds"))
if (file.exists(imp_list_file)) {
  cat("Loading saved imp_list from:", imp_list_file, "\n")
  imp_list <- readRDS(imp_list_file)
} else {
  cat("Computing imp_list and saving to:", imp_list_file, "\n")
  set.seed(imp_seed)
  imp_list <- lapply(seq_len(M), function(m) {
    set.seed(imp_seed + m)
    missForest::missForest(X_na, verbose = FALSE)$ximp
  })
  saveRDS(imp_list, file.path(var_dir, basename(imp_list_file)))
}

# Save everything the methods need ----------------------------------------------------------------
analysis_vars_file <- file.path(var_dir, "analysis_variables.rds")
analysis_vars <- list(
  X_stand = X_stand, X_na = X_na, X_cc = X_cc, X_cc_sf = X_cc_sf, layer_vec = layer_vec,
  lv_na = lv_na, lv_cc = lv_cc, lv_cc_sf = lv_cc_sf, diag_labels = diag_labels,
  missingness_label = missingness_label, mmse_vec = mmse_vec, common_ids = common_ids,
  feats_cc = feats_cc, imp_list_file = imp_list_file, M = M, imp_seed = imp_seed
)
saveRDS(analysis_vars, analysis_vars_file)
cat("Saved analysis variables to:", analysis_vars_file, "\n")
