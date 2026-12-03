# Figures

The figures of the manuscript, each as a PNG (400 dpi) and a PDF. Files are named by figure number: `fig2` to `fig9` for the main figures and `supp2` to `supp10` for the supplementary figures. Figure 1 and Supplementary Figure S1 are conceptual diagrams drawn separately and are not part of this repository.

## Main figures

| Figure | File | Shows |
|---|---|---|
| 2 | `main/fig2` | Modality availability by diagnosis group in ADNI and TCGA |
| 3 | `main/fig3` | ADNI: diagnosis clustering, MMSE R², and availability clustering under each strategy |
| 4 | `main/fig4` | TCGA: disease-group clustering, Karnofsky R², and availability clustering |
| 5 | `main/fig5` | UMAPs of observed-data representations. Each fit is shown twice, side by side: colored by diagnosis and colored by modality availability |
| 6 | `main/fig6` | ADNI: recovery of the complete-data representation after modality loss |
| 7 | `main/fig7` | TCGA: the same |
| 8 | `main/fig8` | UMAPs of tICA representations before and after modality loss |
| 9 | `main/fig9` | Observed-data fitting time per method and strategy |

## Supplementary figures

| Figure | File | Shows |
|---|---|---|
| S2 | `supplementary/supp2` | Adjusted Rand indices for diagnosis and availability clustering |
| S3 | `supplementary/supp3` | Fraction of successful fits per method, strategy, and dataset |
| S4 | `supplementary/supp4` | Semi-synthetic refitting time |
| S5 | `supplementary/supp5` | Further observed-data UMAPs (GPCCA, MCIA, GFA), laid out as in Figure 5; complete-case (CC_SF) fits have no availability panel because every patient in them is complete |
| S6 | `supplementary/supp6` | Feature-ranking recovery after modality loss |
| S7 | `supplementary/supp7` | Patient-level versus feature-level recovery |
| S8 | `supplementary/supp8` | ADNI MCIA and GFA recovery UMAPs |
| S9 | `supplementary/supp9` | TCGA MCIA and GFA recovery UMAPs |
| S10 | `supplementary/supp10` | intNMF sensitivity analysis |

## Redrawing

`python code/figures/render_figures.py` redraws every figure except the UMAPs (5, 8, S5, S8, S9) from the saved results, writing to `build/figures/` so that these copies are never overwritten. The UMAP figures need the private patient-level coordinate archive. Figures 5 and S5 cannot be redrawn without that archive, so their panel titles were updated directly in the published images, using the same font, size, and position as the figure code. The plotted points are unchanged. The data file behind each figure is listed in [docs/results_guide.md](../docs/results_guide.md), and the SHA-256 checksum of each published PNG is in [docs/figure_provenance.csv](../docs/figure_provenance.csv).
