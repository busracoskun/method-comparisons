"""Fit MOFA and CMF on TCGA, either on bootstrap replicates or once on the full cohort.

Launched by run_benchmark.py (tcga-observed). Importing mofa_cmf_tcga swaps the TCGA data loader,
SIS, and imputation into the shared MOFA/CMF module, which then runs exactly as it does for
ADNI. OBSERVED_MODE ("bootstrap" or "full") chooses the analysis.

Outputs: <output>/tcga/bootstrap_python/ or full_python/ (results) and fits_python/ (saved fits).
"""

import os
from pathlib import Path
import mofa_cmf_tcga as tcga

# Settings for this run, taken from the environment variables set by run_benchmark.py
pm = tcga.base
mode = os.environ["OBSERVED_MODE"]
work = Path(os.environ["BENCH_WORK_DIR"])
settings = pm.Settings(
    data_dir=tcga.TCGA_INPUT_DIR,
    out_dir=work / ("full_python" if mode == "full" else "bootstrap_python"),
    model_dir=work / "fits_python", save_models=os.environ["SAVE_BOOT_MODELS"] == "1",
    models=tuple(os.environ["PY_METHODS"].split(",")), bootstrap_B=int(os.environ["B_BOOT"]),
    bootstrap_start=int(os.environ["BOOT_START"]), n_jobs_bootstrap=int(os.environ["BOOT_CORES"])
)
if mode == "full":
    pm.run_full_benchmark(settings)
else:
    pm.run_benchmark(settings)
