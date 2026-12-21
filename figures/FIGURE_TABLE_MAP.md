# Figures and tables of the paper and the files of this repository

Made by `figures/make_figure_table_map.py` from `figures/SOURCES_figures.md`, `figures/SOURCES_supplementary_figures.md`, `figures/SOURCES_tables.md` and `tables/TABLES.md`. The complete list of source files of each item, with md5 sums and commits, is in the file named in the last column. Tables M1-M3 of Supplementary Methods S1 are not made in this repository.

| Item | Output | Made by | Source data | Full list in |
|---|---|---|---|---|
| Figure 1 | `figures/out/Figure1_design_timeline` (.pdf, .png, .tiff) | `figures/make_figures.py` | 20 files: `analysis/effects/` (9), `analysis/p4/real/` (9), `figures/data/` (2) | SOURCES_figures.md |
| Figure 2 | `figures/out/Figure2_mouse_component` (.pdf, .png, .tiff) | `figures/make_figures.py` | 5 files: `analysis/results/` (1), `analysis/p4/real/` (3), `analysis/exploratory/` (1) | SOURCES_figures.md |
| Figure 3 | `figures/out/Figure3_predictions_sensitivity` (.pdf, .png, .tiff) | `figures/make_figures.py` | 2 files: `analysis/p4/real/` (2) | SOURCES_figures.md |
| Figure 4 | `figures/out/Figure4_direct_similarity` (.pdf, .png, .tiff) | `figures/make_figures.py` (with `make_figures_b.py`) | `analysis/posthoc/02_direct_similarity.tsv` | SOURCES_figures.md |
| Figure 5 | `figures/out/Figure5_indicators_gene_sets` (.pdf, .png, .tiff) | `figures/make_figures.py` (with `make_figures_b.py`) | 7 files: `analysis/p4/real/` (5), `analysis/exploratory/` (1), `analysis/genes/` (1) | SOURCES_figures.md |
| Figure 6 | `figures/out/Figure6_two_coefficients_oxphos` (.pdf, .png, .tiff) | `figures/make_figures.py` (with `make_figures_b.py`) | 3 files: `analysis/exploratory/` (3) | SOURCES_figures.md |
| Figure M1 (Supplementary Methods S1) | `figures/out/FigureM1_simulations` (.pdf, .png, .tiff) | `figures/make_figures.py` | 4 files: `sim/results_v1/` (2), `sim/results/` (2) | SOURCES_figures.md |
| Figure S1 | `figures/out/FigureS1_mdx_reads` (.pdf, .png, .tiff) | `figures/make_supp.py` | `analysis/v2/mdx_genotype.tsv` | SOURCES_supplementary_figures.md |
| Figure S2 | `figures/out/FigureS2_sensitivity_all` (.pdf, .png, .tiff) | `figures/make_supp.py` | 2 files: `analysis/p4/real/` (2) | SOURCES_supplementary_figures.md |
| Figure S3 | `figures/out/FigureS3_readings_by_truth` (.pdf, .png, .tiff) | `figures/make_supp.py` | `analysis/posthoc/01_false_nonconservation.tsv` | SOURCES_supplementary_figures.md |
| Figure S4 | `figures/out/FigureS4_indicator_genes_all` (.pdf, .png, .tiff) | `figures/make_supp.py` | `analysis/p4/real/results/indicator_genes.tsv` | SOURCES_supplementary_figures.md |
| Figure S5 | `figures/out/FigureS5_patient_level` (.pdf, .png, .tiff) | `figures/make_supp.py` | `analysis/exploratory/results/E4_per_patient.tsv` | SOURCES_supplementary_figures.md |
| Figure S6 | `figures/out/FigureS6_gene_sets_all` (.pdf, .png, .tiff) | `figures/make_supp.py` | `analysis/exploratory/results/E1_gene_set_fits.tsv` | SOURCES_supplementary_figures.md |
| Figure S7 | `figures/out/FigureS7_oxphos_all` (.pdf, .png, .tiff) | `figures/make_supp.py` | 2 files: `analysis/exploratory/` (2) | SOURCES_supplementary_figures.md |
| Figure S8 | `figures/out/FigureS8_GSE43698_sex` (.pdf, .png, .tiff) | `figures/make_supp.py` | 2 files: `analysis/p4/real/` (2) | SOURCES_supplementary_figures.md |
| Figure S9 | `figures/out/FigureS9_GSE156267_labels` (.pdf, .png, .tiff) | `figures/make_supp.py` | 4 files: `analysis/v2/` (1), `pipeline/gene_level/` (1), `analysis/posthoc/` (2) | SOURCES_supplementary_figures.md |
| Figure S10 | `figures/out/FigureS10_correlation_differences` (.pdf, .png, .tiff) | `figures/make_supp.py` | `analysis/posthoc/09_correlation_differences.tsv` | SOURCES_supplementary_figures.md |
| Figure S11 | `figures/out/FigureS11_injury_only_target` (.pdf, .png, .tiff) | `figures/make_supp.py` | `analysis/posthoc/11_injury_only_target.tsv` | SOURCES_supplementary_figures.md |
| Table 1 | `tables/Table1_datasets.tsv`, `.docx`, `Table1_footnotes.txt` | `figures/make_tables.py` | 30 files: `tables/dataset_roles.tsv`, `ledger/datasets.tsv`, `ledger/samples.tsv`, `analysis/effects/` (11), `analysis/p4/real/` (16) | SOURCES_tables.md |
| Table 2 | `tables/Table2_model_selection.tsv`, `.docx` | `figures/make_tables.py` | 4 files: `analysis/exploratory/` (3), `analysis/p4/real/` (1) | SOURCES_tables.md |
| Table S1 | `tables/TableS1_versions_tags.tsv` | `figures/make_tables.py` | 3 files: `figures/data/` (3) | SOURCES_tables.md |
| Table S2 | `tables/TableS2_gene_sets.tsv` | `figures/make_tables.py` | 2 files: `analysis/genes/` (1), `analysis/p4/real/` (1) | SOURCES_tables.md |
| Table S3 | `tables/TableS3_sensitivity_all.tsv` | `figures/make_tables.py` | `analysis/p4/real/results/sensitivity_predictions.tsv` | SOURCES_tables.md |
| Table S4 | `tables/TableS4_secondary_dele1_proteome.tsv` | `figures/make_tables.py` | 2 files: `analysis/p4/real/` (2) | SOURCES_tables.md |
| Table S5 | `tables/TableS5_model_selection_all.tsv` | `figures/make_tables.py` | 4 files: `analysis/exploratory/` (3), `analysis/p4/real/` (1) | SOURCES_tables.md |
| Table S6 | `tables/TableS6_simulation_by_condition.tsv` | `figures/make_tables.py` | `sim/results/loo_v10.tsv` | SOURCES_tables.md |
| Table S7 (S7b) | `analysis/posthoc/01_summary.tsv`, `analysis/posthoc/01_false_nonconservation.tsv` | `analysis/posthoc/01_rerun_sim.py`, `01_summarize.py` | the result files are the table (post hoc analysis; inputs are described in `analysis/posthoc/RESULTS_posthoc.md`) | tables/TABLES.md |
| Table S8 | `tables/TableS8_bayes.tsv` | `figures/make_tables.py` | `analysis/p4/real/results/bayes.tsv` | SOURCES_tables.md |
| Table S9 (S9b) | `analysis/posthoc/05_filter_sensitivity.tsv`, `analysis/posthoc/05_indicator_gene_status.tsv` | `analysis/posthoc/05a_effects_mincount.R`, `05_filter_sensitivity.py` | the result files are the table (post hoc analysis; inputs are described in `analysis/posthoc/RESULTS_posthoc.md`) | tables/TABLES.md |
| Table S10 | `analysis/posthoc/02_direct_similarity.tsv` | `analysis/posthoc/02_direct_similarity.py` | the result files are the table (post hoc analysis; inputs are described in `analysis/posthoc/RESULTS_posthoc.md`) | tables/TABLES.md |
| Table S11 | `analysis/posthoc/04_core_vs_rest.tsv` | `analysis/posthoc/04_core_vs_rest.py` | the result files are the table (post hoc analysis; inputs are described in `analysis/posthoc/RESULTS_posthoc.md`) | tables/TABLES.md |
| Table S12 (b, c) | `analysis/posthoc/06_GSE156267_marker_genes.tsv`, `06_GSE156267_samples.tsv`, `06_GSE43698_sex_probes.tsv` | `analysis/posthoc/06_label_checks.py` | the result files are the table (post hoc analysis; inputs are described in `analysis/posthoc/RESULTS_posthoc.md`) | tables/TABLES.md |
| Table S13 (b-d) | `analysis/posthoc/08_miR133b_genotype.tsv`, `08_miR133b_sensitivity.tsv`, `08_miR133b_components.tsv` | `analysis/posthoc/08a_effects_miR133b.R`, `08_miR133b_sensitivity.py`, `08b_mir133b_reads.sh`, `08c_mir133b_count.py` | the result files are the table (post hoc analysis; inputs are described in `analysis/posthoc/RESULTS_posthoc.md`) | tables/TABLES.md |
| Table S14 | `tables/TableS14_GSE18715_samples.tsv` | `figures/make_tables.py` | 3 files: `meta/parsed/` (2), `analysis/p4/real/` (1) | SOURCES_tables.md |
| Table S16 | `tables/TableS16_core_robustness.tsv` | `figures/make_tables.py` | `analysis/posthoc/10_core_robustness.tsv` | SOURCES_tables.md |
| Table S17 | `tables/TableS17_injury_only_target.tsv` | `figures/make_tables.py` | `analysis/posthoc/11_injury_only_target.tsv` | SOURCES_tables.md |
| Table S18 | `tables/TableS18a_shared_arrays.tsv`, `tables/TableS18b_prediction5.tsv`, `tables/TableS18c_contrast_correlations.tsv`, `tables/TableS18d_two_series.tsv` | `figures/make_tables.py` | 5 files: `analysis/posthoc/` (5) | SOURCES_tables.md |
