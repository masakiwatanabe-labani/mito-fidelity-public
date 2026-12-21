# mito-fidelity

**Mouse Models of Mitochondrial Myopathy Reproduce the Induction of Key Stress-Response Genes but Show Limited Transcriptome-Wide Concordance with Patient Muscle**

Masaki Watanabe, Nobuya Sasaki (Kitasato University)

Manuscript in preparation for submission to *Genes* (MDPI); not yet submitted. DOI: not yet assigned.

This repository holds the analysis plan, the code and the results of a staged, preregistered re-analysis of public transcriptome data. It asks whether the transcriptional response shared by mouse models of primary mitochondrial disease in skeletal muscle is reproduced in muscle from patients.

Documents written up to 2026-12-04 are in Japanese; documents written afterwards are in English. The preregistration, its change log and the plan of the post hoc analyses have English translations (`prereg/PREREGISTRATION.en.md`, `prereg/CHANGELOG.en.md`, `prereg/POSTHOC_PLAN.en.md`); **the Japanese originals are authoritative**. Documents that were frozen with the results keep the wording of their time (for example "non-primary models" for what the paper calls injury models).

## Research questions

1. **(a) Is there a common component?** Do four groups of mouse mitochondrial-disease models (Chchd10, Cox10, Twinkle, Polg) share a component of gene-expression change that is recovered when each group is left out in turn?
2. **(b) Is it conserved in humans?** Does the component, estimated in mouse only, appear in muscle from patients with mitochondrial disease?
3. **(c) Is it specific?** Is it specific to primary mitochondrial dysfunction, or shared with muscle diseases whose primary cause is not mitochondrial (muscular dystrophies and others)?

Design in one paragraph: each dataset is reduced to one vector of per-gene effects (log2 difference, disease or model vs control). The **common component** ĉ is the mean of the four mouse mitochondrial group effects; a **non-specific injury component** n̂ is the mean of three mouse **injury models** (mdx, denervation, C26 cachexia), whose primary cause is not mitochondrial. A target dataset's effect is regressed on (ĉ, n̂) with an errors-in-variables correction; the coefficient on ĉ is on a scale where the average mouse mitochondrial model equals 1. Human cohorts, a myotube inhibitor experiment (positive control) and an exercise-training experiment (negative control) were held out and opened once. Decision rules were fixed before opening.

## Status and headline results

The registered analyses of the held-out data were run once, on 2026-12-04 (`analysis/RESULTS_phase4.md`, tag `phase4-results-v1.2`). Names of the predictions are those of the paper; the number under which each was registered is in parentheses.

| Prediction | Coefficient [interval] | Reading by the registered rule |
|---|---|---|
| Leave-one-group-out in mouse (prediction 1; post hoc after the genotypes of one dataset were assigned from reads) | 4 of 4 groups positive | not counted as confirmatory |
| Conservation in patients (prediction 2) | −0.25 [−0.44, −0.04] | no effect of meaningful size |
| Mitochondrial myopathy vs dystrophy (prediction 3) | 0.35 [0.12, 0.58] | supported (sensitive to the sex covariate) |
| Positive control, DMD (prediction 5; coefficient of the injury component) | 0.61 [0.37, 0.85] | met |
| Positive control, myotubes (prediction 6) | 0.58 [0.35, 0.84] | met |
| Negative control, exercise (prediction 7) | 0.49 [0.22, 0.76] | **not met** |

Exploratory analyses added after the decisions are kept apart in `analysis/exploratory/` (`RESULTS_exploratory.md`).

## Post hoc analyses

Post hoc analyses were added before submission, after the held-out data had been opened and the registered decisions made (twelve items in the plan; item 7 is a set of checks, not an analysis). The plan was written, committed, tagged and pushed **before each analysis was run**: `prereg/POSTHOC_PLAN.en.md` (Japanese original `POSTHOC_PLAN.md`), tag `posthoc-plan-v1` (commit `5ed4795`, 2026-12-08 10:31 JST; items 1-7) and tag `posthoc-plan-v1.1` (`f4be6b7`, 2026-12-08 17:56 JST; item 8) and tag `posthoc-plan-v1.2` (`e550d2a`, 2026-12-18 17:34 JST; item 9, differences between the correlations of Figure 4, added in response to a co-author's comment; results in the same file and in Supplementary Figure S10) and tag `posthoc-plan-v1.3` (`6570455`, 2026-12-19 08:41 JST; items 10 and 11, robustness of the correlation in the stress-response core and simulation of a target that carries only the injury component, added in response to external comments on the manuscript; Supplementary Tables S16 and S17, Supplementary Figure S11) and tag `posthoc-plan-v1.4` (`7df8d94`, 2026-12-21 11:39 JST; item 12: the same arrays are held in two GEO series, GSE38417 and GSE109178, and the values of the two series did not agree; prediction 5 and the correlation across contrasts with the same arrays counted once; Supplementary Table S18). Results: `analysis/posthoc/RESULTS_posthoc.md`. They do not change any registered decision, frozen result or assignment of samples. Main results, as given in that file:

- **Simulations.** When the true coefficient was 0.3 or larger, the upper limit of the adopted interval fell below 0.3 in 0–0.09% of replicates in the 40 conditions near the measured values (at most 2.2% in any condition) and in 0.01–0.04% in the two sets of 500 conditions (at most 3.3% in any condition). In no replicate with a true coefficient of 0.10 or larger was the upper limit below 0.
- **Direct similarity without regression, all analysis genes.** Pearson correlation between the common component and the effect in each patient cohort: −0.04 to 0.06 (all three resampling intervals included zero); between patient cohorts: 0.14 to 0.26; between each mouse group and the component built without it: 0.36 to 0.51.
- **Direct similarity, stress-response core (36 genes).** 0.58 to 0.73 between the common component and the patient cohorts; 0.50 to 0.66 between patient cohorts for the same genes; 0.44 to 0.74 for each of the four RNA-seq models taken alone.
- **Core against the remaining genes.** In the three patient cohorts the slope of the patient effect on the mouse loading was 0.32 within the core and −0.14 in the 9,599 genes outside all gene sets (difference 0.46, 95% resampling interval 0.29 to 0.59); none of 10,000 matched gene sets reached the slope of the core.
- **Inclusion of genes.** Three wider definitions enlarged the set of analysis genes from 10,230 to between 11,115 and 15,196 and changed none of the five readings. *GDF15* and *FGF21* stayed outside the set under all three.
- **GSE156267 (mdx).** With the genotype from reads, *Dmd* was lower in mdx (log2 difference −1.40) and six genes known to rise in mdx muscle were higher (1.5 to 4.4); with the registered genotype none of the seven differed (−0.9 to 0.6).
- **miR-133b in GSE156267.** By the assignment from library names, 3 of the 7 mdx and 4 of the 8 wild-type animals lacked miR-133b; the preset rule could not confirm the assignment from reads. With miR-133b as a covariate, or within either assigned genotype, the readings of predictions 2, 3, 6 and 7 were unchanged; for prediction 5 the estimate within animals assigned wild-type miR-133b (4 vs 4) was unstable (1.15 [−4.26, 6.56]; 35% of resamples gave no coefficient).

## How the analysis was conducted

The analysis code was written and run by Claude Code (Anthropic), an AI coding agent, under the direction of the principal investigator (M.W.), who gave the instructions in a numbered series of instruction documents, made the decisions recorded in `prereg/CHANGELOG.md`, and reviewed each report before the next step. Every version of the plan (the preregistration, its clarifications, and the plan of the post hoc analyses) was committed before the analysis it governs was run; the tags and commit times are listed below and in Supplementary Table S1, and Figure 1b shows their order. The instruction documents themselves are not in this repository.

## Directory layout

| Path | Contents |
|---|---|
| `prereg/` | Preregistration (`PREREGISTRATION.md`, current text; older versions `PREREGISTRATION.v*.md`), change log, the unadopted v2.0 draft, the plan of the post hoc analyses (`POSTHOC_PLAN.md`), English translations |
| `ledger/` | Dataset and sample ledgers built from GEO metadata and the original papers (`datasets.tsv`, `samples.tsv`) and audit notes |
| `meta/` | Parsed GEO metadata, gene sets, orthologue table, notes on the literature, the check made before public release (`PUBLIC_RELEASE_CHECK.md`), the list of third-party files with sources and licences (`THIRD_PARTY_SOURCES.md`) and the script that fetches the ones not distributed (`fetch_third_party.sh`). Large third-party files are not tracked (see `.gitignore`) |
| `scripts/` | Scripts that built the ledger (system Python, standard library only) |
| `pipeline/` | Uniform RNA-seq processing (salmon 2.12.0, GENCODE M39): fetch, quantification, gene-level tables, read-level checks of registered annotations (`qc/`), manifests, checksums. FASTQ and quantification output are not tracked |
| `sim/` | Simulations used to choose and check the interval and decision rules (`DESIGN.md`, `RESULTS_v*.md`) |
| `analysis/` | Mouse stage ("Phase 3"): `01_design.py` … `07_bayes.py`, `lib_components.py`, `effects/`, `results/`, `RESULTS_phase3_v1.1.md` |
| `analysis/v2/` | Mouse analyses after the first mouse results (genotypes of GSE156267 assigned from reads, one-component design) |
| `analysis/p4/` | Held-out data ("Phase 4"): `01_target_effects.R`, `02_phase4.py`, `inputs_real.R`, `targets_*.yaml`; `dry/` = end-to-end rehearsal on stand-in data, `real/` = the actual run (`qc/`, `effects/`, `results/`) |
| `analysis/exploratory/` | Exploratory analyses added after the registered decisions |
| `analysis/posthoc/` | Post hoc analyses (plan recorded before each run): code, result files, `RESULTS_posthoc.md`, `RUNLOG.tsv` (seeds, numbers of resamples, run times) |
| `figures/` | Figure and table generators (`make_figures.py` with `make_figures_b.py` for Figures 1-6 and Figure M1, `make_supp.py` for Supplementary Figures S1-S9, `make_tables.py`, `make_figure_table_map.py`; shared code in `common.py`), output in `figures/out/` (PDF, 300 dpi PNG and TIFF; the first version of the figures is kept in `figures/out_v1/`), the colour-vision simulation (`cvd_sim.py`, output in `figures/cvd/`), and the record of source files and commits (`SOURCES_figures.md`, `SOURCES_supplementary_figures.md`, `SOURCES_tables.md`) |
| `tables/` | Tables 1–2 and supplementary tables (`TABLES.md`, `*.tsv`); `dataset_roles.tsv` holds the hand-written role descriptions |
| `manuscript/` | Drafts of the Methods section and the figure legends (the manuscript itself is not in the repository) |
| `env/` | Software versions (`README.md`, lock files, install logs). The environments themselves are not tracked |
| `instructions/` | Note on the instruction documents from which the analysis was run (the documents themselves are not yet here) |

## Tags

| Tag | Commit | Meaning |
|---|---|---|
| `prereg-v1.0` | `05d94b3` | Preregistration v1.0, committed before any estimation |
| `prereg-v1.1` | `e052cbb` | v1.1: corrections made before the mouse stage (Twinkle group, gene sets, indicator-gene list) |
| `phase3-prereg-v1.1` | `ab7ce33` | Frozen mouse results under v1.1. Prediction 1 not met (undecidable) under the registered rule |
| `prereg-v1.2` | `9b96a5e` | v1.2: genotypes of GSE156267 assigned from reads, because the registered genotypes did not agree with the reads; prediction 1 becomes post hoc. Made after seeing mouse results, before opening held-out data |
| `prereg-v1.2-clarified` | `8f1e95f` | Eight points settled before opening the held-out data (section 18) |
| `prereg-v1.2-clarified-2` | `f251d27` | Handling of sex in GSE43698, settled after quality control and before the decisions were run (section 18.1) |
| `phase4-results-v1.2` | `914b19e` | Frozen results of the registered analyses of the held-out data: decisions, secondary and sensitivity analyses |
| `posthoc-plan-v1` | `5ed4795` | Plan of the post hoc analyses (items 1-7), recorded before they were run |
| `posthoc-plan-v1.1` | `f4be6b7` | Plan of the post hoc analyses, version 1.1 (item 8 added), recorded before it was run |
| `posthoc-plan-v1.2` | `e550d2a` | Plan of the post hoc analyses, version 1.2 (item 9, differences between correlations, added on 2026-12-18), recorded before it was run |
| `posthoc-plan-v1.3` | `6570455` | Plan of the post hoc analyses, version 1.3 (items 10 and 11, robustness of the correlation in the core and simulation of an injury-only target, added on 2026-12-19), recorded before they were run |
| `posthoc-plan-v1.4` | `7df8d94` | Plan of the post hoc analyses, version 1.4 (item 12, the same arrays held in two GEO series, added on 2026-12-21), recorded before it was run |

Everything after `phase4-results-v1.2` is exploratory, post hoc or documentation.

## Figures and tables of the paper

Made mechanically by `figures/make_figure_table_map.py` (also written to `figures/FIGURE_TABLE_MAP.md`). "Source data" gives the number of result files read and the folders they are in; the complete lists, with md5 sums and the commit in which each file last changed, are in the file named in the last column. Tables M1-M3 of Supplementary Methods S1 are not made in this repository.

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

## Reproducing

The work was done on one Mac (arm64, 18 cores, 64 GB, macOS). Versions are in `env/README.md`.

**Environment.**

- Python 3.9.6, virtual environment at `env/venv` from `env/requirements.lock.txt` (numpy 2.0.2, scipy 1.13.1, pandas 2.3.3, matplotlib 3.9.4, numpyro 0.19.0, cmdstanpy 1.3.2 with CmdStan 2.40.0).
- R 4.6.1 with Bioconductor 3.24 packages in `env/Rlib` (`R_LIBS_USER=env/Rlib`): limma 4.0.0, edgeR 5.0.0, affy 1.92.0 and annotation packages (`env/Rlib.install.log`, `env/Rlib.install_p4.log`).
- salmon 2.12.0, fastp 1.4.0 and sra-tools 3.4.1 in micromamba environments (`env/*.packages.txt`).
- All commands are run from the repository root.
- **Before running the pipeline, change the line `ROOT=` in `pipeline/config.sh`** to the path of the repository on your machine (it holds the path on the machine that was used).
- **Third-party files that are not distributed** (full texts and supplementary files of articles, and a few database records; 27 files) are fetched again with `bash meta/fetch_third_party.sh`, which compares each file with the md5 recorded in `meta/THIRD_PARTY_SOURCES.md`. No analysis script reads them; they are the sources from which the ledger, the gene lists and the checks of registered annotations were prepared.

**Order of the steps.**

1. **Fetch and quantify.** `pipeline/00_reference.sh` builds the GENCODE M39 salmon index. `pipeline/02_run_manifest.sh <manifest> … fetch|quant` fetches and quantifies the runs listed in `pipeline/manifests/`; `pipeline/03b_gene_level.py <manifest>` makes gene-level tables. Details and the special cases (3′-tag libraries, adapter trimming) are in `pipeline/README.md`.
2. **Effects and components in mouse.** `analysis/01_design.py` → `02_filter.R` → `03_gene_universe.py` → `04_effects.R` → `05_boot.py` → `06_main.py` (→ `07_bayes.py`). The mdx contrast with genotypes assigned from reads, used from v1.2, is made by `analysis/v2/01_mdx_regroup.R`.
3. **Predictions on the held-out data.**
   - `bash pipeline/10_fetch_heldout.sh` downloads the GEO series matrices and authors' count tables into `analysis/p4/heldout/`, records md5 sums in `pipeline/checksums/heldout_md5.txt`, and quantifies the 12 GSE132234 samples. The platform annotation `meta/platforms/GPL13607.full.txt` and the HGNC table are fetched separately (sources in `env/README.md` and `meta/`).
   - `env/venv/bin/python analysis/p4/00_protein_table.py`
   - `Rscript analysis/p4/01_target_effects.R real` (quality tables and per-contrast effects)
   - `OMP_NUM_THREADS=6 env/venv/bin/python analysis/p4/02_phase4.py real` (decisions, secondary and sensitivity analyses; bootstrap seeds are fixed in `analysis/lib_components.py`)
   - Replace `real` by `dry` to run the rehearsal on stand-in data, which needs no held-out data.
4. **Exploratory.** `Rscript analysis/exploratory/p3_age.R`, then `OMP_NUM_THREADS=6 env/venv/bin/python analysis/exploratory/explore.py`.
5. **Post hoc** (usage lines are at the top of each script; seeds and numbers of resamples are in `analysis/posthoc/RUNLOG.tsv`).
   - `analysis/posthoc/01_rerun_sim.py <v10|v7|one> <workers>`, then `01_summarize.py`
   - `02_direct_similarity.py`; `04_core_vs_rest.py`
   - `05a_effects_mincount.R`, then `05_filter_sensitivity.py`
   - `06_label_checks.py`
   - `08a_effects_miR133b.R`, then `08_miR133b_sensitivity.py`; `08b_mir133b_reads.sh <run>` for each of the 16 runs, then `08c_mir133b_count.py`
   - `01_summarize.py`, `02_figure.py` and `06_label_checks.py` also write figures under their earlier names (FigureS8-S10); the figures of the paper are drawn in the next step.
6. **Figures and tables.** `env/venv/bin/python figures/make_figures.py`, `figures/make_supp.py`, `figures/make_tables.py` (Tables 1 and 2 also as `.docx`), `figures/make_figure_table_map.py`, then `figures/cvd_sim.py` for the colour-vision simulation. All numbers are read from result files; model descriptions, tissues and ages in Table 1 come from `tables/dataset_roles.tsv`.

**Files that are not tracked and have to be fetched or regenerated.**

| Files | How to obtain them |
|---|---|
| SRA and FASTQ files, salmon output, gene-level tables (`pipeline/sra/`, `fastq/`, `gsa/`, `quant/`, `gene_level/`) | Step 1, from the run lists in `pipeline/manifests/`; md5 sums of the downloads are in `pipeline/checksums/` |
| Reference index (`pipeline/ref/`) | `pipeline/00_reference.sh`; `MD5SUMS` and the salmon version are tracked |
| Per-sample expression matrices and bootstrap arrays of each contrast (`E.tsv.gz`, `W.tsv.gz`, `boot.npy`) | Regenerated by steps 2, 3 and 5 (seeds fixed in the code) |
| Held-out series matrices and authors' count tables (`analysis/p4/heldout/`) | `pipeline/10_fetch_heldout.sh`; md5 sums in `pipeline/checksums/heldout_md5.txt` |
| GEO SOFT files (`meta/geo_soft/`), supplementary files of papers (`meta/lin2024_suppl/`, `meta/epmc/`, proteome downloads), HGNC table, Mouse MitoCarta3.0, MGI marker list, unpacked Reactome gene sets, Ensembl homology file, array CEL files (`pipeline/arrays/`) | Sources and dates in `meta/gene_sets/modules/SOURCES.md` (md5 in `SOURCES.md5`), `meta/orthologs/CHECKSUMS`, `scripts/` and `env/README.md` |
| Software environments (`env/venv`, `env/Rlib`, micromamba environments, CmdStan) | From the lock files and package lists in `env/` |

**Run times that were recorded** (wall-clock, on the machine above; no time is given where none was recorded).

| Step | Time | Source |
|---|---|---|
| Final check of the interval by simulation: 500 conditions × 300 replicates, 13 parallel processes | 3 h 59 min | `sim/DESIGN.md` section 21, `sim/RESULTS_v4.md` |
| Post hoc re-run of that simulation, 14 workers | 13,675 s | `analysis/posthoc/RUNLOG.tsv` |
| Post hoc re-run, 40 conditions near the measured values, 14 workers | 1,082 s | same |
| Post hoc re-run, 500 conditions of the one-component design, 14 workers | 8,828 s | same |
| Direct similarity (1,000 resamples) | 264 s | same |
| Core against the remaining genes (10,000 permutations, 1,000 resamples) | 23 s | same |

Other simulation runs have their times in `sim/results*/*.timing.json`. Times of fetching and quantification were not recorded as totals.

## Known limitations to keep in mind

- GSE156267 (mdx): the registered genotypes did not agree with the reads at the mutation site; genotypes were assigned from reads after the result with the registered groups had been seen (`pipeline/qc/LABELS_GSE156267.md`; post hoc checks in `analysis/posthoc/RESULTS_posthoc.md`).
- GSE43698: the registered sex did not agree with expression in 5 of 29 samples, and the registered age of the mitochondrial patients is age at onset (`pipeline/qc/LABELS_GSE43698.md`).
- The negative control was not met, and the two coefficients of the two-component model are strongly negatively related across datasets (`analysis/exploratory/RESULTS_exploratory.md`). A positive coefficient is not by itself evidence for the common component.
- Simulated coverage of the intervals falls below 0.90 under some conditions (`prereg/PREREGISTRATION.md` section 9.1).
- The bound 0.3 used for "no effect of meaningful size" and for the negative control was set by the principal investigator before any effect was estimated (`prereg/CHANGELOG.md`, changes 0.5 → 0.6 and 0.6 → 1.0). The reason, the power found in the simulations, is given in section 2.6 of the Methods of the paper; the instruction documents in which the bound was set are not in this repository (`instructions/README.md`).

## About the public repository

The public repository is https://github.com/masakiwatanabe-labani/mito-fidelity-public (private until the manuscript is submitted). It is a copy of the original repository from which the full texts and supplementary files of third-party articles, and a few database records with personal e-mail addresses, have been removed **from the whole history** (27 paths, listed in `meta/REMOVED_FROM_HISTORY.txt` of the public copy and in section 1 of `meta/THIRD_PARTY_SOURCES.md`). Nothing else differs: the order of the commits, their messages, authors and dates, the names of the tags and every other file are the same.

- Because files were removed from the history, **the commit hashes of the public copy differ from those of the original**. `HASH_MAP.tsv` in the public copy gives, for every commit, the original hash, the hash in the public copy, the commit time, the tag and the first line of the message.
- **The hashes in Supplementary Table S1 of the paper, and in the tables of this README, are those of the original repository.** They are the ones whose commit and push times were recorded before the analyses were run. Figure 1b shows only the order of the plans and the results, with the names of the tags; it carries no hash, date or time. The hashes, the commit times and the time of the first push that contains each commit are in Supplementary Table S1 (`tables/TableS1_versions_tags.tsv`).
- **In the public copy, too, the hashes written inside commit messages and documents are those of the working (original) repository**: the change logs, the result documents and Supplementary Table S1 were not rewritten. Each of them can be looked up in `HASH_MAP.tsv` to find the corresponding commit of the public copy.
- The original repository is kept private, with its history, tags and record of pushes unchanged, and will be disclosed to editors and reviewers on request.
- **From its first push (9 December 2026) the public copy is not rebuilt**, so that its hashes stay fixed. Each later commit of the original repository is added to the public copy as one commit with the same changes, followed by a commit that adds its row to `HASH_MAP.tsv`; the history of the public copy is never rewritten and never force-pushed.

## Licence and citation

- **Code** (`*.py`, `*.R`, `*.sh`, `*.stan`, `pipeline/`, `scripts/`): MIT License, copyright (c) 2026 Masaki Watanabe and Nobuya Sasaki (`LICENSE`).
- **Documents, figures and tables** made in this project (`prereg/`, `manuscript/`, `figures/out/`, `tables/`, the `RESULTS_*.md` files and the other documents and result files): CC BY 4.0 (`LICENSE-docs.md`).
- **Third-party material kept in the repository** (records from GEO, SRA, ENA, PRIDE, Europe PMC, BioStudies, Ensembl and Reactome; the MSigDB Hallmark gene sets): not covered by these licences; the terms of each source apply (`meta/THIRD_PARTY_SOURCES.md`).
- **Citation**: `CITATION.cff` (repository: https://github.com/masakiwatanabe-labani/mito-fidelity-public). The date of release and the DOI of the article will be added after submission.
