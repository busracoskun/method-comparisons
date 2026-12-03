# Shared R setup: every R analysis script sources this file first.
#
# It checks that the script was launched through run_benchmark.py (which sets CLEAN_ROOT and the
# input and output paths as environment variables) and defines load_dataset(), which loads one
# dataset together with all the method code into a single R environment.

CLEAN_ROOT <- Sys.getenv("CLEAN_ROOT")
if (!nzchar(CLEAN_ROOT)) stop("Use python run_benchmark.py so paths are configured.")
options(stringsAsFactors = FALSE)
.libPaths(c(Sys.getenv("R_LIBS_USER"), file.path(Sys.getenv("HOME"), "R", "4.5"), .libPaths()))

# Build and return an R environment that holds everything needed to analyse one dataset.
#
#   dataset   "adni" or "tcga"
#   observed  TRUE for the observed-data analysis, which also builds the NA, CC_SF, and MI_SF
#             input matrices (code/observed_data/prepare_<dataset>.R)
#
# Files are sourced into the environment in this order: external BIDIFAC code (if needed), the
# shared helpers and dataset-specific method wrappers (code/methods/), the prepared inputs
# (code/preprocessing/), and finally the observed-data strategy inputs.
load_dataset <- function(dataset, observed = FALSE) {
  stopifnot(dataset %in% c("adni", "tcga"))
  suppressPackageStartupMessages(library(dplyr))

  # The environment starts with the input and output locations set by run_benchmark.py
  e <- new.env(parent = .GlobalEnv)
  e$CLEAN_ROOT <- CLEAN_ROOT
  e$PROJECT_DIR <- Sys.getenv("BENCH_WORK_DIR")
  e$ADNI_INPUT_DIR <- Sys.getenv("ADNI_INPUT_DIR")
  e$TCGA_INPUT_DIR <- Sys.getenv("TCGA_INPUT_DIR")

  # Path of an input file, or of its .gz copy when only the compressed file exists
  e$input_file <- function(folder, name) {
    path <- file.path(folder, name)
    if (!file.exists(path) && file.exists(paste0(path, ".gz"))) paste0(path, ".gz") else path
  }

  # Path of a cached intermediate file (feature selections, imputations). A copy in
  # CACHE_INPUT_DIR is preferred, so earlier preparations can be reused without recomputing them.
  e$cache_file <- function(name) {
    folder <- Sys.getenv("CACHE_INPUT_DIR")
    cached <- file.path(folder, name)
    if (nzchar(folder) && file.exists(cached)) cached else file.path(e$VARIABLE_DIR, name)
  }

  # Intermediate files go to <output>/variables; saved model fits go to <output>/fits
  e$VARIABLE_DIR <- file.path(e$PROJECT_DIR, "variables")
  e$CLEAN_MODEL_DIR <- file.path(e$PROJECT_DIR, "fits")
  dir.create(e$VARIABLE_DIR, recursive = TRUE, showWarnings = FALSE)

  # Method code. BIDIFAC is not an R package; its source file is downloaded separately
  # (code/download_external_sources.py) and loaded only when BIDIFAC is requested.
  if ("bidifac" %in% strsplit(Sys.getenv("R_METHODS"), ",", fixed = TRUE)[[1]]) {
    source(
      Sys.getenv("BIDIFAC_FILE", file.path(CLEAN_ROOT, "external_sources", "bidifac", "BIDIFAC.R")),
      local = e
    )
  }
  source(file.path(CLEAN_ROOT, "code", "methods", "shared.R"), local = e)
  source(file.path(CLEAN_ROOT, "code", "methods", paste0(dataset, ".R")), local = e)

  # Some wrappers call package functions without the package:: prefix, as the original analysis
  # session did, so those packages are attached here for the methods that need them.
  packages <- c(icluster = "iClusterPlus", fabia = "fabia", intnmf = "IntNMF", nemo = "SNFtool")
  selected <- strsplit(Sys.getenv("R_METHODS"), ",", fixed = TRUE)[[1]]
  for (p in unique(unname(packages[intersect(names(packages), selected)]))) {
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }

  # Prepared inputs, then (observed-data runs only) the NA, CC_SF, and MI_SF matrices
  source(
    file.path(CLEAN_ROOT, "code", "preprocessing", paste0("load_prepared_", dataset, ".R")), local = e
  )
  if (observed) {
    prepare_file <- file.path(CLEAN_ROOT, "code", "observed_data", paste0("prepare_", dataset, ".R"))
    source(prepare_file, local = e)
  }
  e
}
