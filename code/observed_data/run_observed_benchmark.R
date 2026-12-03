# Observed-data analysis for the 18 R methods.
#
# Launched by run_benchmark.py (pipelines adni-observed and tcga-observed). Fits every requested
# method under each of the three strategies (NA, CC_SF, MI_SF) and records how well the latent
# components align with diagnosis, the continuous clinical outcome, and modality availability.
#
# OBSERVED_MODE chooses what to run:
#   bootstrap  replicates BOOT_START to BOOT_START + B_BOOT - 1 (patients resampled each time)
#   full       one fit on the whole cohort
#   prepare    only build and cache the inputs (used before the Python MOFA/CMF scripts)
#
# Output: <output>/<dataset>/bootstrap_r/<first>-<last>.csv (bootstrap) or full_r/full.csv,
# with one row per method, strategy, and replicate.

source(file.path(Sys.getenv("CLEAN_ROOT"), "code", "load_dataset.R"))
dataset <- Sys.getenv("BENCH_DATASET")
e <- load_dataset(dataset, observed = TRUE)
mode <- Sys.getenv("OBSERVED_MODE", "bootstrap")
if (mode == "prepare") quit(save = "no")

# Methods to run. Only seven R methods can fit incomplete inputs, so only they run under NA.
methods <- strsplit(Sys.getenv("R_METHODS"), ",", fixed = TRUE)[[1]]
na_methods <- intersect(methods, c("rgcca", "gpcca", "block_pls", "gipca", "bsf", "nemo", "bidifac"))
# CIA and O2PLS accept exactly two modalities, so they are skipped for three-modality TCGA
if (dataset == "tcga" && length(unique(e$layer_vec)) > 2) {
  methods <- setdiff(methods, c("cia", "o2pls"))
}

# Run settings and output folder
B <- as.integer(Sys.getenv("B_BOOT", "10"))
first <- as.integer(Sys.getenv("BOOT_START", "1"))
cores <- as.integer(Sys.getenv("BOOT_CORES", "1"))
save_models <- Sys.getenv("SAVE_BOOT_MODELS") == "1"
out <- file.path(Sys.getenv("BENCH_WORK_DIR"), if (mode == "full") "full_r" else "bootstrap_r")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Fit every method under each strategy ------------------------------------------------------------
rows <- list()
for (style in c("NA", "CC_SF", "MI_SF")) {
  selected <- if (style == "NA") na_methods else methods
  if (!length(selected)) next
  if (mode == "bootstrap") {
    # Under CC_SF and MI_SF, the methods that can and cannot fit incomplete inputs are run as two
    # separate groups, as in the original analysis (this keeps the original random-number streams)
    groups <- if (style == "NA") {
      list(na_methods)
    } else {
      list(intersect(selected, na_methods), setdiff(selected, na_methods))
    }
    result <- dplyr::bind_rows(lapply(groups, function(group) {
      if (!length(group)) {
        return(NULL)
      }
      e$bootstrap_pipe_parallel(
        X_stand = e$X_stand, layer_vec = e$layer_vec, diag_labels = e$diag_labels,
        miss_labels = e$missingness_label, mmse_vec = e$mmse_vec, style = style,
        B = B, boot_start = first, models = group, n_factors = 3L, seed = 100L, mc.cores = cores,
        imputed_list = e$imp_list, save_models = save_models, model_dir = e$CLEAN_MODEL_DIR
      )
    }))
  } else if (mode == "full") {
    # Full-cohort fits. As in the original analysis, no random seed is set here, so methods with
    # random initialization can differ slightly from the saved full-cohort results.
    if (style == "NA") {
      result <- e$run_NA(
        e$X_na, e$lv_na, e$diag_labels, e$missingness_label,
        e$mmse_vec, selected, 3L, save_models, e$CLEAN_MODEL_DIR, style, 0L
      )
    } else if (style == "CC_SF") {
      result <- e$run_complete(
        e$X_cc_sf, e$lv_cc_sf, e$diag_labels, e$missingness_label,
        e$mmse_vec, selected, 3L, save_models, e$CLEAN_MODEL_DIR, style, 0L
      )
    } else {
      raw <- e$run_multiple_complete(
        e$imp_list, e$layer_vec, e$diag_labels, e$diag_labels,
        e$missingness_label, data.frame(MMSE = e$mmse_vec), selected,
        fs = TRUE, n_factors = 3L, save_models = save_models, model_dir = e$CLEAN_MODEL_DIR,
        style = style, boot = 0L
      )
      saveRDS(raw, file.path(out, "MI_SF_raw.rds"))
      result <- e$summarise_mi_results(raw)
    }
  } else {
    stop("Invalid observed mode")
  }
  result$style <- style
  rows[[style]] <- result
}

# Save the combined results -----------------------------------------------------------------------
all <- dplyr::bind_rows(rows)
tag <- if (mode == "full") "full" else sprintf("%04d-%04d", first, first + B - 1L)
saveRDS(all, file.path(out, paste0(tag, ".rds")))
write.csv(all, file.path(out, paste0(tag, ".csv")), row.names = FALSE)
