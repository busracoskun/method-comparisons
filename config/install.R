# Install the R packages needed to rerun the experiments (not needed to redraw the figures).
#
# Usage:  Rscript --vanilla config/install.R
# Packages that are already installed are skipped. This script is never run by the analyses
# themselves. environment/r_packages_recorded.csv lists the versions of a later installation used
# to check the code; it is not a complete record of the versions used for the manuscript runs.

# Packages from CRAN
cran <- c(
  "missForest", "SIS", "dplyr", "tibble", "matrixStats", "clusterCrit", "mclust",
  "r.jive", "RGCCA", "IntNMF", "GFA", "OmicsPLS", "ade4", "SNFtool", "FactoMineR", "T4transport",
  "gplots", "denoiseR", "Matrix", "remotes", "uwot", "jsonlite"
)
install.packages(setdiff(cran, rownames(installed.packages())), repos = "https://cloud.r-project.org")
# Packages from Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
bioc <- c("iClusterPlus", "fabia", "omicade4", "mixOmics")
BiocManager::install(setdiff(bioc, rownames(installed.packages())), ask = FALSE, update = FALSE)
# Packages installed directly from GitHub
repos <- c(
  GPCCA = "Kaversoniano/GPCCA", BSFP = "sarahsamorodnitsky/BSFP",
  tensorICA = "jinghan1018/tensorICA", SLIDE = "irinagain/SLIDE", NEMO = "Shamir-Lab/NEMO/NEMO"
)
for (pkg in names(repos)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    remotes::install_github(repos[[pkg]], dependencies = TRUE, upgrade = "never")
  }
}
# GIPCA and BIDIFAC are not packages; fetch their source files with
#   python code/download_external_sources.py --download
# The GitHub packages above are installed from each repository's current main branch, which may
# have changed since the manuscript runs. environment/r_packages_recorded.csv records the commit
# of each GitHub package in the checking installation.
