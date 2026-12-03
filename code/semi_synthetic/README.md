# Semi-synthetic analysis

Measures how well each method recovers its own complete-data representation after a modality is removed.

1. **Reference fit.** Each method is fitted once to the complete cases (450 ADNI and 465 TCGA patients). This is the `ground_truth` stage.
2. **Remove a modality.** In each task, one modality is removed for a random subset of patients, at a target rate of 20% or 70%, under MCAR, MAR, or MNAR. Under MAR the chance of removal depends on the remaining modalities; under MNAR it depends on the removed modality itself.
3. **Impute and refit.** The removed values are filled in with missForest and the method is refitted.
4. **Compare.** The refit is compared with the reference: patient scores (RV coefficient, Gromov-Wasserstein distance), feature rankings (Spearman correlation, top-50 Jaccard overlap), and reconstructed data.

The design is fixed: 600 tasks (3 mechanisms x 2 rates x 100 repetitions), and within each task every modality of each dataset is removed in turn. Task numbers map to conditions as follows: 1-100 MCAR 20%, 101-200 MAR 20%, 201-300 MNAR 20%, 301-400 MCAR 70%, 401-500 MAR 70%, 501-600 MNAR 70%.

All scripts here are launched by `run_benchmark.py` (pipelines `adni-semisynthetic` and `tcga-semisynthetic`) with `--mode ground_truth`, `--task <1-600>`, or `--mode combine`.

## Files

| File | Language | Role |
|---|---|---|
| `modality_loss_and_recovery.R` | R | The whole experiment: data setup, missingness generation, recovery metrics, and the three stages. |
| `run_recovery_benchmark.R` | R | Picks the stage to run for the R methods. |
| `run_mofa_cmf_recovery.py` | Python | The same experiment for MOFA and CMF. It sources the R script (up to its entry-point marker line) so that the masks, imputations, and metrics are identical. |

Do not edit or move the line `# ENTRY POINT` near the end of `modality_loss_and_recovery.R`: the Python script locates it by its exact text.

The saved results from the manuscript are in `results/semi_synthetic/`. intNMF was evaluated separately (Figure S10), because its nonnegative preprocessing makes its reconstruction metrics incomparable with the other methods'.
