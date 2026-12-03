# Configuration

| File | Purpose |
|---|---|
| `default.json` | Default run settings read by `run_benchmark.py`: input and output folders, R and Python executables, bootstrap range, number of cores, and the default method lists. All settings are described in [docs/settings.md](../docs/settings.md). |
| `host.example.json` | A template for machine-specific settings. Copy it to `host.local.json` and edit the copy. |
| `host.local.json` | Your machine-specific settings (input data locations, R installation, cores). Not tracked by Git, and created by you; it overrides `default.json` automatically. |
| `external_sources.json` | The GIPCA and BIDIFAC source files: download URL (a fixed GitHub commit), local path, and SHA-256 checksum. Read by `code/download_external_sources.py`. |
| `install.R` | Installs the R packages needed to rerun the experiments: `Rscript --vanilla config/install.R`. |

A typical `host.local.json`:

```json
{
  "adni_input_dir": "/secure/storage/adni",
  "tcga_input_dir": "/secure/storage/tcga",
  "cores": 4
}
```

Input folders may be anywhere on the machine; output folders must stay inside the repository, and `run_benchmark.py` refuses any that do not.
