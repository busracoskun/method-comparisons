# Results guide

This guide goes from the manuscript to the repository: for each figure and each group of numbers in the text, it names the saved file and the script behind it. To go the other way, from a file to what it contains, see [results/README.md](../results/README.md).

## Figures

Main figures are numbered 2-9 and supplementary figures S2-S10 (Figures 1 and S1 are conceptual diagrams and have no data). Redraw any of them from the repository root with `python code/figures/render_figures.py --figure <number>`. The UMAP figures (5, 8, S5, S8, S9) also need the [private coordinate archive](reproducibility.md#umap-inputs). File checksums are in [figure_provenance.csv](figure_provenance.csv).

| Figure | Plot | Plotting module | Saved results |
|---|---|---|---|
| 2 | [Observed modality missingness](../figures/main/fig2.png) | [aggregate.py](../code/figures/aggregate.py) | [missingness_by_group.csv](../results/observed_data/missingness_by_group.csv) |
| 3 | [ADNI clinical alignment](../figures/main/fig3.png) | [observed_figures.py](../code/figures/observed_figures.py) | [clinical_alignment_plotted_summary.csv](../results/observed_data/clinical_alignment_plotted_summary.csv), [clinical_alignment_bootstrap_summary.csv](../results/observed_data/clinical_alignment_bootstrap_summary.csv), [diagnosis_missingness_references.csv](../results/observed_data/diagnosis_missingness_references.csv) |
| 4 | [TCGA clinical alignment](../figures/main/fig4.png) | [observed_figures.py](../code/figures/observed_figures.py) | [clinical_alignment_plotted_summary.csv](../results/observed_data/clinical_alignment_plotted_summary.csv), [clinical_alignment_bootstrap_summary.csv](../results/observed_data/clinical_alignment_bootstrap_summary.csv), [diagnosis_missingness_references.csv](../results/observed_data/diagnosis_missingness_references.csv) |
| 5 | [Observed-data UMAPs](../figures/main/fig5.png) | [embeddings.py](../code/figures/embeddings.py) | [observed_umap_fit_summary.csv](../results/observed_data/observed_umap_fit_summary.csv) and authorized UMAP inputs |
| 6 | [ADNI semi-synthetic recovery](../figures/main/fig6.png) | [aggregate.py](../code/figures/aggregate.py) | [recovery_full_metric_summary.csv](../results/semi_synthetic/recovery_full_metric_summary.csv) |
| 7 | [TCGA semi-synthetic recovery](../figures/main/fig7.png) | [aggregate.py](../code/figures/aggregate.py) | [recovery_full_metric_summary.csv](../results/semi_synthetic/recovery_full_metric_summary.csv) |
| 8 | [tICA recovery UMAPs](../figures/main/fig8.png) | [embeddings.py](../code/figures/embeddings.py) | [adni_gene_tica_umap_selection.csv](../results/semi_synthetic/adni_gene_tica_umap_selection.csv), [adni_meta_tica_umap_selection.csv](../results/semi_synthetic/adni_meta_tica_umap_selection.csv), [tcga_methylation_tica_umap_selection.csv](../results/semi_synthetic/tcga_methylation_tica_umap_selection.csv), [tcga_rppa_tica_umap_selection.csv](../results/semi_synthetic/tcga_rppa_tica_umap_selection.csv) and authorized UMAP inputs |
| 9 | [Observed-data runtime](../figures/main/fig9.png) | [aggregate.py](../code/figures/aggregate.py) | [observed_runtime_summary.csv](../results/diagnostics/observed_runtime_summary.csv) |
| S2 | [Adjusted Rand index](../figures/supplementary/supp2.png) | [aggregate.py](../code/figures/aggregate.py) | [adjusted_rand_plotted_values.csv](../results/observed_data/adjusted_rand_plotted_values.csv), [fitting_reliability_plotted_values.csv](../results/diagnostics/fitting_reliability_plotted_values.csv) |
| S3 | [Fitting reliability](../figures/supplementary/supp3.png) | [aggregate.py](../code/figures/aggregate.py) | [fitting_reliability_plotted_values.csv](../results/diagnostics/fitting_reliability_plotted_values.csv), [reliability_all_methods_datasets_strategies.csv](../results/diagnostics/reliability_all_methods_datasets_strategies.csv) |
| S4 | [Semi-synthetic runtime](../figures/supplementary/supp4.png) | [aggregate.py](../code/figures/aggregate.py) | [semisynthetic_runtime_summary.csv](../results/diagnostics/semisynthetic_runtime_summary.csv) |
| S5 | [Additional observed-data UMAPs](../figures/supplementary/supp5.png) | [embeddings.py](../code/figures/embeddings.py) | [diagnosis_distributions.csv](../results/diagnostics/diagnosis_distributions.csv), [full_cohort_metrics_by_saved_fit.csv](../results/observed_data/full_cohort_metrics_by_saved_fit.csv) and authorized UMAP inputs |
| S6 | [Feature recovery](../figures/supplementary/supp6.png) | [aggregate.py](../code/figures/aggregate.py) | [feature_recovery_plotted_values.csv](../results/semi_synthetic/feature_recovery_plotted_values.csv) |
| S7 | [Patient versus feature recovery](../figures/supplementary/supp7.png) | [aggregate.py](../code/figures/aggregate.py) | [patient_feature_recovery_plotted_values.csv](../results/semi_synthetic/patient_feature_recovery_plotted_values.csv) |
| S8 | [ADNI MCIA/GFA recovery UMAPs](../figures/supplementary/supp8.png) | [embeddings.py](../code/figures/embeddings.py) | [mcia_gfa_umap_selection.csv](../results/semi_synthetic/mcia_gfa_umap_selection.csv) and authorized UMAP inputs |
| S9 | [TCGA MCIA/GFA recovery UMAPs](../figures/supplementary/supp9.png) | [embeddings.py](../code/figures/embeddings.py) | [mcia_gfa_umap_selection.csv](../results/semi_synthetic/mcia_gfa_umap_selection.csv) and authorized UMAP inputs |
| S10 | [intNMF sensitivity](../figures/supplementary/supp10.png) | [aggregate.py](../code/figures/aggregate.py) | [intnmf_recovery_plotted_values.csv](../results/semi_synthetic/intnmf_recovery_plotted_values.csv), [intnmf_sensitivity_metrics_by_repetition.csv](../results/semi_synthetic/intnmf_sensitivity_metrics_by_repetition.csv) |

## Table 1

[method_configurations.csv](method_configurations.csv) lists the 20 methods with their language, whether they can fit incomplete data, and where their settings are in [code/methods/](../code/methods/).

## Letters in Figure 9

Some cells of Figure 9 show a letter instead of a run time:

| Letter | Meaning |
|---|---|
| `U` | Unsupported: the method cannot fit incomplete data, so the NA strategy was not run |
| `–` | No attempt was recorded in the saved results |
| `F` | Attempts were recorded, but none succeeded |
| `M` | Fits succeeded, but their run times were not recorded |

The TCGA MOFA and CMF records are in the last group: all 1,000 records per strategy succeeded, but their `elapsed_seconds` field is empty, so their run times cannot be recovered without refitting.

## Numbers in the text

Recovery means quoted in the text pool the finite values of all successful repetitions. Figure S6 instead gives each mechanism equal weight within a cell, so its values can differ slightly from pooled means. The pooled table records the number of values behind each estimate.

| Finding | Saved result and calculation |
|---|---|
| Assay availability and cohort composition | [missingness_by_group.csv](../results/observed_data/missingness_by_group.csv), [tcga_marginal_missingness.csv](../results/diagnostics/tcga_marginal_missingness.csv), [diagnosis_distributions.csv](../results/diagnostics/diagnosis_distributions.csv), [tcga_missingness_by_diagnosis.csv](../results/diagnostics/tcga_missingness_by_diagnosis.csv), [diagnosis_missingness.R](../code/diagnostics/diagnosis_missingness.R) |
| Diagnosis–availability reference lines and TCGA complete-case comparison | [diagnosis_missingness_references.csv](../results/observed_data/diagnosis_missingness_references.csv), [diagnosis_missingness_indices.csv](../results/diagnostics/diagnosis_missingness_indices.csv), [tcga_complete_case_adjusted_rand.csv](../results/observed_data/tcga_complete_case_adjusted_rand.csv) |
| Clinical diagnosis Rand indices, clinical outcome R², and availability alignment | [bootstrap_metric_summary.csv](../results/observed_data/bootstrap_metric_summary.csv), [adni_bootstrap_results.csv](../results/observed_data/adni_bootstrap_results.csv), [tcga_bootstrap_results.csv](../results/observed_data/tcga_bootstrap_results.csv), [summarize_results.py](../code/summaries/summarize_results.py) |
| Full-cohort estimates and fit-level scalars | [full_cohort_metrics_for_publication.csv](../results/observed_data/full_cohort_metrics_for_publication.csv), [full_cohort_metrics_by_saved_fit.csv](../results/observed_data/full_cohort_metrics_by_saved_fit.csv), [adni_full_cohort_saved_fits.csv](../results/observed_data/adni_full_cohort_saved_fits.csv), [tcga_full_cohort_imputation_fits.csv](../results/observed_data/tcga_full_cohort_imputation_fits.csv), [tcga_full_cohort_intnmf_imputation_fits.csv](../results/observed_data/tcga_full_cohort_intnmf_imputation_fits.csv), [tcga_full_cohort_mofa_cmf_imputation_fits.csv](../results/observed_data/tcga_full_cohort_mofa_cmf_imputation_fits.csv), [format_full_cohort_results.py](../code/summaries/format_full_cohort_results.py) |
| Fit coverage, absence, and numerical errors | [missing_bootstrap_records.csv](../results/observed_data/missing_bootstrap_records.csv), [bootstrap_fit_success_counts.csv](../results/observed_data/bootstrap_fit_success_counts.csv), [gipca_bidifac_failure_signatures.csv](../results/diagnostics/gipca_bidifac_failure_signatures.csv), [gipca_bidifac_sparse_support_by_status.csv](../results/diagnostics/gipca_bidifac_sparse_support_by_status.csv), [gpcca_duplicate_features.csv](../results/diagnostics/gpcca_duplicate_features.csv), [gpcca_covariance_controls.csv](../results/diagnostics/gpcca_covariance_controls.csv), [gipca_bidifac_targeted_diagnostics.json](../results/diagnostics/gipca_bidifac_targeted_diagnostics.json) |
| Genes and proteins retained by feature screening | [cc_sf_selection_summary.csv](../results/diagnostics/cc_sf_selection_summary.csv), [cc_sf_saved_reconstruction_feature_counts.csv](../results/diagnostics/cc_sf_saved_reconstruction_feature_counts.csv), [full_fit_selection_summary.csv](../results/diagnostics/full_fit_selection_summary.csv), [tcga_screening.R](../code/diagnostics/tcga_screening.R) |
| Main recovery, mechanism comparisons, and rate contrasts | [recovery_metric_summary.csv](../results/semi_synthetic/recovery_metric_summary.csv), [recovery_metrics_by_repetition.csv](../results/semi_synthetic/recovery_metrics_by_repetition.csv), [pooled_recovery_summary.csv](../results/diagnostics/pooled_recovery_summary.csv), [recovery_by_mechanism.csv](../results/diagnostics/recovery_by_mechanism.csv), [feature_recovery_20_vs_70.csv](../results/diagnostics/feature_recovery_20_vs_70.csv), [feature_recovery_summary.py](../code/diagnostics/feature_recovery_summary.py) |
| Run-time distributions | [observed_runtime_summary.csv](../results/diagnostics/observed_runtime_summary.csv), [semisynthetic_runtime_summary.csv](../results/diagnostics/semisynthetic_runtime_summary.csv), [semisynthetic_runtime_by_mechanism.csv](../results/diagnostics/semisynthetic_runtime_by_mechanism.csv), [runtime_summary.py](../code/diagnostics/runtime_summary.py) |

The origin and checksum of every file in `results/` are listed in [result_provenance.csv](result_provenance.csv).
