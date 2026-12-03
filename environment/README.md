# Recorded package versions

Package versions recorded when the repository code was checked. They are a reference for setting up a similar environment, **not** a complete record of the versions used for the original manuscript runs.

| File | Contents |
|---|---|
| `r_packages_recorded.csv` | R packages used by the methods, with their versions and, for packages installed from GitHub, the commit (`source_sha`) |
| `python_packages_recorded.txt` | Python packages of the experiment environment (MOFA, CMF, rpy2, and their dependencies) |

The files used to install software are in the repository root (`environment.yml`, `requirements.txt`, `requirements_experiments.txt`) and in `config/install.R`. Because some method packages are installed from the current GitHub version and some fits use random initialization, a rerun can differ slightly from the saved results; see [docs/reproducibility.md](../docs/reproducibility.md).
