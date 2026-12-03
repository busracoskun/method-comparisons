# Figures

Draws the manuscript figures from the saved results in `results/`.

```bash
python code/figures/render_figures.py                 # every figure the saved results support
python code/figures/render_figures.py --figure 6      # one figure; use s4 for Supplementary Figure S4
```

Figures are written as 400 dpi PNG and PDF files to `build/figures/main/` and `build/figures/supplementary/`, with the same file names as the published copies in `figures/`. The published copies are never overwritten.

| File | Role |
|---|---|
| `render_figures.py` | Entry point: maps each figure number to its data file and plotting function. |
| `aggregate.py` | Plotting functions for every figure drawn from summary tables (2, 6, 7, 9, S2, S3, S4, S6, S7, S10). |
| `observed_figures.py` | Figures 3 and 4 (clinical alignment). Checks that the plotted values agree with the bootstrap summary before drawing. |
| `embeddings.py` | The UMAP figures (5, 8, S5, S8, S9). These need the private patient-level coordinate archive, passed with `--coordinate-archive`. |
| `figure_style.py` | Shared fonts, colors, markers, and method display names. |
| `missingness_mechanisms.py` | An exploratory plot of the mechanism comparisons described in the Results text. Not a manuscript figure. |
| [`patient_visualizations/`](patient_visualizations/) | Helpers that produced the private UMAP coordinates. They need patient-level data. |

[docs/results_guide.md](../../docs/results_guide.md) lists the data file behind each figure.
