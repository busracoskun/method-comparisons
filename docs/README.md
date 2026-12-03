# Documentation

| File | Use it to |
|---|---|
| [results_guide.md](results_guide.md) | Find the saved file and the script behind any figure or number in the manuscript |
| [settings.md](settings.md) | Look up every run setting and command-line option of `run_benchmark.py` |
| [reproducibility.md](reproducibility.md) | Understand what can be reproduced, what needs private data, and why a rerun may differ slightly from the saved results |
| [method_configurations.csv](method_configurations.csv) | See, for each of the 20 methods, its language, whether it can fit incomplete data (NA strategy), and where its settings are in the code (Table 1 of the manuscript) |
| [figure_provenance.csv](figure_provenance.csv) | Check a published figure file against its SHA-256 checksum |
| [result_provenance.csv](result_provenance.csv) | Trace each file in `results/` to the original analysis output it was copied or derived from, with its checksum |

The code is described in [code/README.md](../code/README.md) and the result files in [results/README.md](../results/README.md).

In `result_provenance.csv`, `source_file` names the file in the original (private) analysis folders, and `relationship` states how the repository copy relates to it: an unchanged copy (`byte-identical` or `existing scalar CSV`), a copy with absolute file paths shortened to file names, or a table recalculated from other saved results.
