# Settings

`run_benchmark.py` reads its settings in layers, each overriding the one before:

1. `config/default.json`: the defaults, tracked in Git.
2. `config/host.local.json`: your machine-specific values, if the file exists (create it from `config/host.example.json`; Git ignores it).
3. A JSON file given with `--config`, if any.
4. Command-line options, which apply to that run only.

## Configuration values

| Setting | Default | Change it when |
|---|---|---|
| `adni_input_dir` | `data/adni` | The ADNI input files are stored elsewhere |
| `tcga_input_dir` | `data/tcga` | The TCGA input files are stored elsewhere |
| `cache_input_dir` | `data/cache` | Cached private inputs are stored elsewhere |
| `output_dir` | `private_outputs` | Outputs should go to another folder inside the repository |
| `rscript` | `Rscript` | A specific R executable is needed |
| `python` | `python` | A specific Python executable is needed |
| `bootstrap_count` | `10` | A different number of observed-data bootstrap replicates is wanted (the manuscript used 1,000) |
| `bootstrap_start` | `1` | Continuing from a later replicate, for example to split the 1,000 replicates into chunks |
| `cores` | `1` | More processor cores are available |
| `save_models` | `false` | The fitted model objects should be kept (they are patient-level, so they stay in the output folder) |
| `repetitions` | `100` | Do not change: this is part of the fixed semi-synthetic design |
| `r_home` | `null` | Python (rpy2) cannot find the R installation |
| `r_library` | `null` | The R packages are in a private library |
| `library_paths` | `[]` | Extra shared-library folders are needed at run time |
| `observed_methods`, `semisynthetic_methods` | all methods | Only some methods should run by default |

The order of the method lists matters: methods share random-number streams within a run, so changing the order can change the results of the original runs.

## Command-line options

```bash
python run_benchmark.py <pipeline> [options]
```

| Option | Meaning |
|---|---|
| `pipeline` | `adni-observed`, `tcga-observed`, `adni-semisynthetic`, or `tcga-semisynthetic` |
| `--mode` | The stage to run (see below) |
| `--methods` | A comma-separated subset of methods, for example `mofa,cmf` |
| `--engine` | `all` (default), `r` (R methods only), or `python` (MOFA and CMF only) |
| `--count`, `--start` | Number of bootstrap replicates and the first replicate number |
| `--task` | Semi-synthetic task number, 1-600 |
| `--output` | Output folder for this run (must be inside the repository) |
| `--config` | An extra JSON file of settings, applied on top of the two configuration files |
| `--check` | Check the settings and input files, then stop without fitting anything |
| `--tcga-intnmf-repair` | Use the seed setting of the separate TCGA intNMF rerun; only valid with `tcga-semisynthetic --methods intnmf` |

### Modes

| Pipeline | Mode | What it does |
|---|---|---|
| observed | `bootstrap` (default) | Fits every method on bootstrap replicates `start` to `start + count - 1` |
| observed | `full` | Fits every method once on the whole cohort |
| observed | `prepare` | Only builds and caches the NA, CC_SF, and MI_SF inputs |
| `adni-observed` | `rescore` | Re-scores saved full-cohort ADNI fits without refitting |
| semi-synthetic | `ground_truth` | Fits the reference models on the complete data; run this first |
| semi-synthetic | `run` (default) | Runs one task, given with `--task` |
| semi-synthetic | `combine` | Combines the finished tasks into one results table |

Example:

```bash
python run_benchmark.py adni-observed --methods mofa,cmf --count 5 --start 1 --output private_outputs/test
```

## Constants inside the scripts

Values written inside the analysis scripts (number of factors, SIS thresholds, missForest settings, seeds, the missingness rates) reproduce the manuscript design and are not run settings. Leave them unchanged unless you intend to run a different analysis.
