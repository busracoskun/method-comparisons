# Patient-level visualization helpers

These scripts produced the patient-level latent scores and UMAP coordinates behind Figures 5, 8, S5, S8, and S9. They are kept so that the construction of those figures is documented. Running them requires patient-level material that is not shared: the authorized input data, the saved model fits, or the private original analysis folder (the directory where the experiments were first run, holding the saved fits and the `variables/` folder). The resulting coordinate archive is what `render_figures.py --coordinate-archive` reads.

| File | Figure | Needs | What it does |
|---|---|---|---|
| `export_latents.R` | 5 | Original analysis folder | Exports the latent scores of saved full-cohort fits, with a seeded UMAP of each. |
| `export_python_scores.py` | 5 | Saved MOFA fits | Exports the TCGA MOFA full-cohort scores with patient IDs. |
| `export_supplementary_observed_latents.R` | S5 | Original analysis folder | Exports the scores of the GPCCA (NA), MCIA (CC_SF), and GFA (MI_SF) full-cohort fits. |
| `select_semisynthetic_examples.py` | 8 | Nothing private | Chooses which tICA repetition to show, using only the saved metrics: the repetition closest to the median RV. |
| `semisynthetic_visualization.R` | 8 | Original analysis folder | Refits the chosen tICA scenario, aligns the refit to the reference, and places it on the reference UMAP. |
| `recreate_supplementary_latents.py` and `.R` | S8, S9 | Authorized input data | Recreates the MCIA and GFA scores for the chosen repetitions in `results/semi_synthetic/mcia_gfa_umap_selection.csv`. |
| `embed_supplementary_latents.R` | S8, S9 | Exported scores | Fits a reference UMAP and places the refitted scores on it. |
| `standalone_r.py` | (any) | Nothing private | Runs one of the R helpers above with the R installation set in `config/`. |

All outputs are patient-level and must stay outside the public repository (for example in `private_outputs/`, which Git ignores).
