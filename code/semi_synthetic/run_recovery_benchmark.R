# Run one stage of the semi-synthetic modality-loss experiment for the R methods.
#
# Launched by run_benchmark.py (adni-semisynthetic or tcga-semisynthetic). The experiment itself is
# defined in modality_loss_and_recovery.R; this file only chooses the stage from SEMISYNTH_MODE:
#   ground_truth  fit every method once on the complete cases (the reference fits)
#   run           run one of the 600 tasks (SEMISYNTH_TASK_ID)
#   combine       gather all finished tasks into combined tables

source(file.path(Sys.getenv("CLEAN_ROOT"), "code", "load_dataset.R"))
source(file.path(CLEAN_ROOT, "code", "semi_synthetic", "modality_loss_and_recovery.R"))

switch(MODE,
  ground_truth = build_ground_truth(),
  run = run_task(as.integer(Sys.getenv("SEMISYNTH_TASK_ID"))),
  combine = combine_tasks(),
  stop("Unknown mode")
)
