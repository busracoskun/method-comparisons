# Summaries

Scripts that turn run-level records into summary tables. The first two need only the saved results in `results/`.

| File | Needs private data? | What it does |
|---|---|---|
| `summarize_results.py` | No | Recomputes the bootstrap and recovery summary tables, fit counts, missing replicates, and run times from the run-level records. With `--verify`, it checks every recomputed table against the saved copy in `results/` and stops if any value differs. Writes to `build/recalculated/`. |
| `format_full_cohort_results.py` | No | Builds the publication table of full-cohort metrics, labelling each value as recorded, not available, or undefined. Writes to `build/`. |
| `combine_run_outputs.py` | Outputs of a new run | Gathers the per-chunk or per-task files of a new experiment run into one table, plus a table of failures and fit counts. Not needed for the saved results, which are already combined. |

```bash
python code/summaries/summarize_results.py --verify
python code/summaries/format_full_cohort_results.py
python code/summaries/combine_run_outputs.py private_outputs/adni observed
```

None of these scripts writes inside `results/`; they refuse output paths there.
