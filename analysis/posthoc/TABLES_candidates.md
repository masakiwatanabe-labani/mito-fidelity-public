## Supplementary Tables S7 and S9-S13: post hoc analyses

All of these were added after the held-out data were opened and the registered decisions were made (plan: `prereg/POSTHOC_PLAN.en.md`, tags `posthoc-plan-v1` and `posthoc-plan-v1.1`; results: `analysis/posthoc/RESULTS_posthoc.md`). Numbers follow the order of first citation in the text (instruction v15); the number each table had as a candidate is given in the last column. The files are the result files of the post hoc analyses and are not renamed.

| Table | Content | File | Number as candidate |
|---|---|---|---|
| Table S7 (S7b) | Simulations: fraction of replicates read as "no effect of meaningful size" (upper limit < 0.3) or with upper limit < 0 when the true coefficient is 0.3 or more; readings by bin of the true value | `analysis/posthoc/01_summary.tsv`, `analysis/posthoc/01_false_nonconservation.tsv` | S8 (S8b) |
| Table S10 | Direct similarity of effects without regression (13 mouse rows x 11 cohorts; Pearson, Spearman, cosine, precision-weighted Pearson, partial correlation given the injury component; four gene scopes; reference values) | `analysis/posthoc/02_direct_similarity.tsv` | S9 |
| Table S11 | Slope within the stress-response core, ATF4 targets and DELE1-dependent genes minus the slope in the remaining genes, with resampling intervals and matched gene permutation | `analysis/posthoc/04_core_vs_rest.tsv` | S10 |
| Table S9 (S9b) | Sensitivity of the five predictions to the inclusion of genes (three variants; registered sensitivity analysis 16 alongside); inclusion status of the 11 indicator genes | `analysis/posthoc/05_filter_sensitivity.tsv`, `analysis/posthoc/05_indicator_gene_status.tsv` | S11 (S11b) |
| Table S12 (b, c) | Re-check of the registered annotations: marker genes and samples of GSE156267; probes of the sex call in GSE43698 | `analysis/posthoc/06_GSE156267_marker_genes.tsv`, `06_GSE156267_samples.tsv`, `06_GSE43698_sex_probes.tsv` | S12 (b, c) |
| Table S13 (b-d) | GSE156267: assigned miR-133b genotype of the 16 files and reads in the deleted stem-loop region; mdx effect with miR-133b as covariate or within either assigned genotype (components, mouse leave-one-group-out, five predictions) | `analysis/posthoc/08_miR133b_genotype.tsv`, `08_miR133b_sensitivity.tsv`, `08_miR133b_components.tsv` | S13 (b-d) |
