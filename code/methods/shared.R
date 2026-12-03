# Helpers shared by the ADNI and TCGA method files (adni.R and tcga.R).
#
# Sourced by load_dataset() before the dataset-specific method file. Contains the loader for the
# external GIPCA code, the function that saves fitted models, and the two functions that apply a
# list of methods to the incomplete matrix (run_NA) and to the imputed matrices
# (run_multiple_complete).

# Return y when x is NULL, otherwise x
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Load the GIPCA source files once per session. GIPCA is not an R package: the original analysis
# loaded its code from the GitHub repository's main branch, which can change. To reproduce the
# results, use the exact snapshot listed in config/external_sources.json (fetched with
# code/download_external_sources.py) rather than a newer version.
load_gipca_once <- local({
  loaded <- FALSE
  function() {
    if (loaded) {
      return(invisible(TRUE))
    }
    folder <- Sys.getenv(
      "GIPCA_SOURCE_DIR", file.path(CLEAN_ROOT, "external_sources", "gipca", "Functions")
    )

    files <- list.files(folder, pattern = "\\.R$", full.names = TRUE)
    if (!length(files)) {
      stop(
        "GIPCA source snapshot missing. See docs/reproducibility.md; supply the documented source snapshot."
      )
    }
    for (f in files) source(f, local = .GlobalEnv)
    loaded <<- TRUE
    invisible(TRUE)
  }
})

# Save one fitted model as <base_dir>/<model>/<model>_<STRATEGY>_<replicate>[_imp<m>].rds and
# return the file path
save_boot_model <- function(obj, model_name, style, boot, imp = NULL, base_dir = CLEAN_MODEL_DIR) {
  model_name <- tolower(model_name)
  style <- toupper(style)
  model_dir <- file.path(base_dir, model_name)
  dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
  imp_part <- if (!is.null(imp)) paste0("_imp", imp) else ""
  model_file <- file.path(model_dir, paste0(model_name, "_", style, "_", boot, imp_part, ".rds"))
  saveRDS(obj, model_file)
  model_file
}

# NA strategy: fit the methods directly on the incomplete matrix. This is run_complete() (defined
# in adni.R / tcga.R) under another name, kept so that the calling code reads clearly.
run_NA <- function(
  X_na, layer_vec, diag_labels, miss_labels, mmse_vec, models, n_factors = 3,
  save_models = FALSE, model_dir = CLEAN_MODEL_DIR, style = "NA", boot = NA_integer_
) {
  run_complete(
    X = X_na, layer_vec = layer_vec, diag_labels = diag_labels, miss_labels = miss_labels,
    mmse_vec = mmse_vec, models = models, n_factors = n_factors, save_models = save_models,
    model_dir = model_dir, style = style, boot = boot
  )
}

# MI_SF strategy: fit the methods on each imputed matrix and return one row per method and
# imputation. With fs = TRUE, SIS screening is run on every imputation and only the features
# selected in at least 4 of the 5 imputations are kept.
run_multiple_complete <- function(
  imp_list, layer_vec, fs_diag_labels, cluster_diag_labels, cluster_miss_labels, clin_df, models,
  fs = FALSE, n_factors = 3, save_models = FALSE, model_dir = CLEAN_MODEL_DIR,
  style = "MI", boot = NA_integer_
) {
  if (fs) {
    feat_lists <- lapply(
      imp_list, function(Xi) sel_SIS(X_complete = Xi, label_vec = fs_diag_labels[rownames(Xi)])
    )
    freq <- table(unlist(feat_lists))
    common_feats <- names(freq)[freq >= 4]
    if (!length(common_feats)) stop("frequency threshold not met")
  }

  # Fit the models on each imputed matrix
  dplyr::bind_rows(lapply(seq_along(imp_list), function(i) {
    Xi <- imp_list[[i]]
    if (fs) {
      Xi <- Xi[, common_feats, drop = FALSE]
      layer_sub <- layer_vec[common_feats]
    } else {
      layer_sub <- layer_vec[colnames(Xi)]
    }

    diag_i <- factor(cluster_diag_labels[rownames(Xi)])
    miss_i <- factor(cluster_miss_labels[rownames(Xi)])
    mmse_i <- if (!is.null(clin_df)) setNames(clin_df[rownames(Xi), "MMSE"], rownames(Xi)) else NULL
    run_complete(
      X = Xi, layer_vec = layer_sub, diag_labels = diag_i, miss_labels = miss_i, mmse_vec = mmse_i,
      models = models, n_factors = n_factors, save_models = save_models, model_dir = model_dir,
      style = style, boot = boot, imp = i
    ) %>% dplyr::mutate(imp = i)
  }))
}
