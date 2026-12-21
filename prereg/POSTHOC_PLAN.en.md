# Plan of the post hoc analyses (version 1)

Written 2026-12-08 (instruction document, version 14). English translation of `POSTHOC_PLAN.md`; the Japanese original prevails. This document plans analyses added **after the held-out data were opened and the registered decisions were made**. It is not a preregistration. It is committed and tagged `posthoc-plan-v1` before anything is run.

## 0. Principles

- The registered decisions, the result files in `analysis/p4/real/` and `analysis/results/`, and the existing tags are not changed.
- New code and output go to `analysis/posthoc/`. Existing code (`sim/`, `analysis/`) is imported and used, not edited.
- Methods are not changed after execution. If a change is needed, work stops and the reason is reported.
- No item adds a decision criterion. Values are reported as they are.
- Seeds, numbers of replicates and run times are recorded in `analysis/posthoc/RUNLOG.tsv`.
- Stopping conditions: (i) the existing summaries of item 1 cannot be reproduced; (ii) more than 5% of resamples give no coefficient; (iii) an item cannot be computed as planned.

## 1. How often "no effect of meaningful size" is read when the coefficient in patients is 0.3 or more

- **Simulations**: `sim/results/loo_final_v7.tsv` (500 conditions), `loo_v10.tsv` (40 conditions near the measured values), `one_v9.tsv` (one-component design, 500 conditions).
- **A re-run is needed**: only per-condition summaries were kept, not the interval of each replicate. `analysis/posthoc/01_rerun_sim.py` imports `sim/loo_sim.py` and `sim/one_sim.py` unchanged and generates the replicates with the same configuration files (`sim/config_loo_final_v7.yaml`, `config_loo_v10.yaml`, `config_one_v9.yaml`), the same seeds (`seed` of the configuration; 300 replicates per condition from `SeedSequence([seed, cond])`) and the same `one_rep`. Only output is added: for each replicate, the point estimate, the true value, the lower and upper limit of the adopted interval (resampling interval combined with the analytic interval) and the fraction of failed resamples. No condition and no method is added.
- **Check of reproduction**: the replicate rows are passed through the original `aggregate`, and every column of the existing TSV must agree to four decimals. If any does not, work stops.
- **Quantities of interest** (scenario A, the target carries the common component): conservation in patients (three cohorts combined, `hm_A`), the same without GSE18715 (`hm_no18715_A`), mitochondrial myopathy vs dystrophy (`ic_A`).
- **Readings** (as in section 9 of the preregistration and `read_rule` in `analysis/p4/lib_p4.py`): lower limit > 0, "supported" (for the three cohorts combined, the point estimate without GSE18715 must also be positive; otherwise "inconclusive"). Not supported and upper limit < 0.3, "no effect of meaningful size". Otherwise "inconclusive". "Supported, but the effect is small" (lower limit > 0 and upper limit < 0.3) is counted as supported, and its number is given separately.
- **What is counted**:
  1. Among replicates whose true value (as defined by regression in the code) is 0.3 or more, the fraction with upper limit < 0.3.
  2. Among the same replicates, the fraction with upper limit < 0.
  3. For bins of the true value (0.10–0.15, 0.15–0.20, 0.20–0.25, 0.25–0.30, 0.30–0.40, 0.40–0.60; lower edge included, upper edge excluded), the fractions of the three readings.
- **Summaries**: all per-condition values are given. For 1 and 2: (i) the fraction over the replicates of all conditions pooled; (ii) the maximum and the median over conditions with at least 30 replicates of true value ≥ 0.3; (iii) a_sd, specific, rho, conserved (and pi_h) of the condition with the maximum. For 3, replicates of all conditions are pooled within each simulation.
- **Reporting rule**: if quantity 1 exceeds 0.10 in the 40 conditions near the measured values (pooled, or the maximum over conditions), this is written at the top of the report.
- **Output**: `analysis/posthoc/01_false_nonconservation.tsv` (long format), replicate-level values `01_replicates_*.tsv.gz`, figure `01_readings_by_truth` (x, bins of the true value; y, fractions of the three readings).

## 2 and 3. Direct comparison without regression, and the table of model × cohort

- **Rows (13)**: the six mouse mitochondrial datasets (GSE273310, GSE224780, GSE199201, GSE18119, CRA022003, GSE21189); "mean of the four groups" (each statistic averaged over the datasets of a group, then over the four groups); ĉ (the statistic of the component itself); the three injury models (regrouped GSE156267, GSE217928, GSE330085); n̂.
- **Columns (11)**: GSE43698 (mitochondrial vs control), GSE129811, GSE18715, GSE1462, GSE42986, GSE43698 dystrophies vs control, GSE6011, GSE38417, GSE109178, myotubes (three inhibitors pooled), exercise (GSE221210). All are read from the frozen effect files.
- **Genes**: those of the 10,230 analysis genes that are measured in the dataset of the column. Four scopes: all genes; the 500 and the 100 genes with the largest |c̃|; the stress-response core (Quirós 2017; 36 in the analysis set). The top genes are chosen from the c̃ of the main analysis (point estimate) and are not re-chosen in resamples.
- **Statistics**: Pearson correlation, Spearman correlation, cosine similarity (all on the effects, unweighted); precision-weighted Pearson correlation (weights, inverse variance of the effect of the column dataset); partial correlation given n̂ (Pearson, unweighted; only for the rows of mitochondrial datasets, the mean of four groups, and ĉ).
- **Intervals**: 2.5 and 97.5 percentiles over 1,000 resamples of individuals. The resamples stored by the main analysis (`boot.npy`; strata and seeds of the main analysis) are used for both row and column.
- **Reference values**: (i) mouse with mouse: the effect of each group (mean within the group) against ĉ built without that group; top genes are chosen from the c̃ without that group. (ii) human with human: the three pairs of the three patient cohorts. (iii) positive control: n̂ against the three DMD cohorts (the n̂ row of the table).
- **No decision is made.**
- **Output**: `02_direct_similarity.tsv` (long format), figure `02_similarity_matrix` (Pearson; all genes and core), a description in English.

## 4. Difference between stress-response genes and the rest

- **Slope**: the formula of exploratory analysis E1 (`analysis/exploratory/explore.py`): within a set, weighted regression through the origin of the effect of the target on c̃, weights being the inverse variance of the target; no errors-in-variables correction. Importing `explore.py` re-runs all of it, so the one line of the formula is copied and its output is checked against the E1 values.
- **Sets**: core (Quirós, 36), ATF4 targets (Reactome R-HSA-380994; 22 in the analysis set), DELE1-dependent genes of Lin 2024 common to both muscles (54). No further set is added.
- **"Rest"**: the genes "in none of the sets" of E1 (in none of its six sets; 9,599). For the ATF4 targets and the Lin common set, the genes of the tested set are removed from the rest.
- **Difference** = slope in the set − slope in the rest. Interval: 2.5 and 97.5 percentiles over 1,000 resamples of individuals (as in E1, the resample columns of both the target and the component).
- **Targets**: each of the three patient cohorts and their mean (mean of the three differences). As controls: mouse leave-one-group-out (four groups; c̃ built without the group; datasets within a group averaged), myotubes (three inhibitors pooled), DMD (each of three cohorts and their mean).
- **Gene permutation**: for each gene of the set, one gene of the rest is drawn without replacement from the same cell (decile of c̃ × decile of mean expression in the target; deciles over the analysis genes measured in that dataset). 10,000 draws. Where a cell has too few genes, matching is on the c̃ decile only, and the number of such genes is reported. The position of the actual slope in the distribution of the slopes of the drawn sets is given (fraction of draws at or above the actual value). For the mean of three cohorts, genes measured in all three are used and the expression decile is formed from the mean of the ranks in the three cohorts. Seed 20261208.
- **Output**: `04_core_vs_rest.tsv`, a description in English.

## 5. Sensitivity to the inclusion of genes

- **Present state**: for the 11 indicator genes, whether each passed the inclusion criterion in each dataset (`filterByExpr` for RNA-seq; measured or not for arrays; `passed` of `indicator_genes.tsv` for targets) and whether it is among the 10,230.
- **Three variants** (fixed here):
  - (a) In the seven mouse RNA-seq datasets used for estimation, the effects are re-made with `min.count` of `filterByExpr` changed from 10 to 5 (procedure of `analysis/04_effects.R` and `analysis/v2/01_mdx_regroup.R`; other arguments, TMM, voom, lmFit, eBayes unchanged). The two array datasets and the effects of the targets (frozen files) are not changed. The analysis set is defined as in the main analysis (genes present in all nine datasets).
  - (b) Effects of the main analysis. A gene is included if it is present in at least three of the four mitochondrial groups and in at least two of the three injury models. Present in a group means present in at least one dataset of the group (the group effect is the mean of the datasets that have it). ĉ and n̂ are, gene by gene, the mean of the groups or models that have the gene. The error variance extends that of the main analysis to missing values: the slope that fits each group to the mean is computed over the genes present in that group; per gene, the sum of squared residuals ÷ (number of groups present − 1) ÷ number of groups present.
  - (c) Both (a) and (b).
- **Coefficients and intervals**: the five predictions, two-component (main) and one-component (predictions 2, 3, 6, 7). Formulas and intervals are the functions of the main analysis (`lib_components.coef`, `interval`, `lib_p4.pooled`, `lib_one.coef1`). 1,000 resamples. Resamples of the re-made effects are produced by the function of the main analysis (seed `[20261240, crc32(tag)]`; because the tags differ, the columns are not those of the main analysis).
- **Check**: the code of this item, run on the effects and the gene set of the main analysis, must first agree with the frozen `predictions.tsv` to three decimals.
- **Report**: for each variant, the number of genes, the number of indicator genes included, and coefficients, intervals and readings. The registered sensitivity analysis 16 (GSE224780 genes by the earlier criterion) is shown alongside.
- **Output**: `05_filter_sensitivity.tsv`, `05_indicator_gene_status.tsv`.

## 6. Re-check of the labels of public data

- **GSE156267**:
  - With the corrected labels (from reads: 7 mdx, 8 wild type) and the registered labels (mdx and double mutant, 8, vs control and miR-133b knockout, 8): difference between groups in log2(TPM + 1) of *Dmd* and of six genes known to rise in mdx (*Myh3*, *Myh8*, *Spp1*, *Postn*, *Lgals3*, *Cd68*; fixed here), as difference of means with Welch's t (descriptive).
  - Principal components: log2(TPM + 1) of the 16 samples (genes with mean TPM ≥ 1, centred by gene); first two components, coloured by corrected and by registered labels.
  - Pattern of the disagreement between the four registered groups and the genotype from reads (table ordered by sample number and library name).
  - GEO SOFT and SRA BioSample records are retrieved again and compared with the stored copies. The date of retrieval is recorded.
- **GSE43698**: list of the probes used for the sex call and the values of the five samples. The GEO record is retrieved again and checked for changes. Items that can be matched against the patient table of the original paper (Kalko 2014) are matched.
- **Output**: `06_label_checks.md` and figures. The handling of the labels is not changed.

## 7. Checks (not analyses)

History of prediction number 4; sign and interval of the Chchd10 × Dele1 interaction; whether the hierarchical Bayesian leave-one-group-out in mouse precedes or follows the label correction; meaning of 1,419 in the protein comparison. Existing files are read and reported; nothing is recomputed.

## 8. Report

`analysis/posthoc/RESULTS_posthoc.md` (Japanese) gives, item by item, the main points of the method, the main numbers, departures from this plan, two or three sentences in English for the manuscript, and the names of tables and figures. Candidate supplementary tables and figures (from Table S8 and Figure S8) are added to `tables/TABLES.md` and `manuscript/FIGURE_LEGENDS_draft.md`. Results are committed; pushing the results waits for the PI's confirmation.

## Addition (version 1.1, 2026-12-08). Item 8: genotype of miR-133b in GSE156267

By the addition to instruction document version 14. The text of version 1 (sections 0 to 8 above) is unchanged, and the principles of section 0 apply. This section is committed, tagged `posthoc-plan-v1.1` and pushed before anything is run. Section "8. Report" above is the report section; this is "item 8" of the instruction document.

**Aim**: the mdx contrast of the main analysis (7 mdx vs 8 wild type by reads) should contain animals lacking miR-133b. We show the composition and ask whether n̂ and the five predictions change when miR-133b is taken into account. Registered decisions, frozen results and the handling of labels are not changed.

### 8-1. Assignment of the genotype

- From the assumption of item 6 (the sequence files were deposited in the order of the library numbers GRL16017 to 16032), each of the 16 files is assigned the miR-133b genotype indicated by the symbol (C, D, M, DM) of the library at its position.
- The correspondence between the symbols and the four registered groups is checked against the GEO sample titles (which contain the library names) and the original paper, with the basis stated. What cannot be confirmed in the paper is reported as such.
- Table: Dmd genotype from reads (mdx / wild type) by assigned miR-133b genotype (knockout / wild type). The 16th file, without reads at the site, is a separate row.

### 8-2. Independent check of the miR-133b genotype

- **Deleted region**: looked up in the original paper of GSE156267, the paper it cites as the source of the miR-133b knockout mouse, and GEO. A region is placed only if the source gives coordinates or a description that can be placed uniquely on the reference genome (the deleted sequence, or a statement such as deletion of the precursor hairpin that corresponds to an annotated feature). In the latter case the annotated coordinates of the precursor (GENCODE M39 / miRBase) are used and it is stated that the region is derived from the description and that its exact ends are unknown. If neither is available, we report "unknown" and count no reads.
- **Counting of reads** (as in item 6 and `pipeline/09_mdx_reads.sh`, `09b_mdx_count.py`): the .sra files of the 16 runs are fetched again (md5 checked against `pipeline/checksums/sra_md5.tsv`); reads containing a 22-base anchor (every 10 bases, both strands) made from the region ± 60 bases of the reference (GRCm39, the genome in `pipeline/ref/gencode_M39`) are extracted and placed on the reference without gaps (overlap of 30 bases or more, 3 mismatches or fewer). **Counted are reads overlapping the deleted region by 20 bases or more** (if the region is shorter than 20 bases, reads containing the whole region). If the region is longer than 5,000 bases, reads are not counted in this way; work stops and this is reported.
- **Host transcripts**: TPM (existing quantification, `pipeline/gene_level/GSE156267_gene_tpm.tsv`) of the genes annotated in the miR-206 / miR-133b region (GENCODE M39; from the start of the miR-206 precursor to the end of the miR-133b precursor, ± 10 kb) in the 16 files. Descriptive; not used for the rule.
- **Rule** (fixed by the instruction document; raw numbers of reads, not normalised): the "group assigned wild type" is the 8 files assigned wild-type miR-133b in 8-1 (the 16th file is on the knockout side). A file is "consistent with knockout" if its reads in the deleted region are fewer than 1/10 of the minimum of those 8; otherwise "consistent with wild type" if it has 3 or more reads; otherwise "undetermined". If the minimum of the 8 is below 3 reads, the whole check is reported as "cannot be confirmed by this method".
- **Report**: numbers of files consistent, inconsistent and undetermined with respect to the assigned genotype. Reads per million are given for reference (not used for the rule). Labels are not corrected even if a file is inconsistent.

### 8-3. Sensitivity analyses (three)

The same 15 files as the main analysis are used (the 16th stays excluded). If 8-2 cannot confirm the genotype, 8-3 is run as "assignment by assumption" and described as such.

- **(a)** The mdx effect is estimated in a linear model with the assigned miR-133b genotype as a covariate (`~ Dmd + miR-133b`).
- **(b)** Only animals assigned wild-type miR-133b (mdx vs wild type).
- **(c)** Only animals assigned miR-133b knockout.
- **Effects**: `rnaseq()` of `analysis/04_effects.R` (`filterByExpr` defaults with the Dmd genotype as group, TMM, voom, lmFit, eBayes), imported without editing the file (as in `05a_effects_mincount.R` of item 5). (a) uses `covs = list(mir = ...)` (strata of the resampling: Dmd by miR-133b); (b) and (c) only restrict the samples. Output in `analysis/posthoc/08_effects/`.
- **Reproduction of the main analysis**: the same path with the 15 files and no covariate must reproduce the frozen `analysis/effects/GSE156267_regrouped/fit.tsv` (same genes, difference of effects < 1e-8). On the Python side, the effects of the main analysis must reproduce the frozen `predictions.tsv` and `prediction1_posthoc.tsv` to three decimals. Otherwise work stops.
- **Components and coefficients**: for each of the three, the mdx effect of the main analysis is replaced and the components are rebuilt (`lib_components.Model`, `P4.predictions`; the other eight datasets and the target effects are the frozen ones). The gene set is defined as in the main analysis (genes present in all nine datasets). 1,000 resamples; seed `[20261240, crc32(tag)]` from the function of the main analysis.
- **Reported**:
  1. Correlation between the mdx effect and that of the main analysis (Pearson over the genes present in both; number of genes). Correlation between the effects of (b) and (c).
  2. Number of genes, reliability of n̂, correlation between ĉ and n̂, γ̂, and the four leave-one-group-out coefficients in mouse with intervals.
  3. Coefficients, intervals and readings of the five predictions (2, 3, 5, 6, 7; also prediction 2 without GSE18715), two-component and one-component. Intervals as in the main analysis.
  4. Any prediction whose reading differs from the main analysis is stated at the top of the report.
- **Stopping conditions**: the main analysis is not reproduced; more than 5% of resamples give no coefficient in any of the three; either group has fewer than 3 animals in (b) or (c).

### Output

`analysis/posthoc/08_miR133b_genotype.tsv` (per sample), `08_miR133b_sensitivity.tsv` (three analyses by prediction), "item 8" added to `RESULTS_posthoc.md` (main points of the method, main numbers, departures from the plan, two or three English sentences). Added to `tables/TABLES.md` as a candidate Table S13. No figure. Results are committed; pushing the results waits for the PI's confirmation.

## Addition (version 1.2, 2026-12-18): item 9, differences between correlations

By instruction document version 21 (response to a comment of a co-author). The text of versions 1 and 1.1 (the sections above) is unchanged. The principles of section 0 apply as they are. This section is written and committed before execution, tagged `posthoc-plan-v1.2` and pushed. Until the push is done, the differences between correlations are not computed (no trial computation, no partial computation, no look at results). Neither the method nor the reading is changed after execution; if a change becomes necessary, work stops and it is reported.

### 9-1. Aim

Figure 4 (items 2 and 3) shows, side by side, the correlations of the expression changes in the patient cohorts with the mouse common component, with mdx and with the injury component, but no interval was given for the differences between those correlations. We show by the interval of the difference whether the common component can be said to be closer to the patients than mdx or the injury component, or the reverse. This adds no decision criterion to the registered predictions.

### 9-2. Definitions

- **Cohorts**: the three patient cohorts (`GSE43698_mito`, `GSE129811_0m`, `GSE18715`).
- **Sets of genes** (defined as in items 2 and 3):
  - Core: the stress-response genes of Quirós that are analysis genes and are measured in that cohort (36, 33, 36).
  - All genes: the analysis genes measured in that cohort (9405, 9195, 9354).
  - Within one cohort and one set, the three correlations use the same genes.
- **Correlations** (Pearson correlation across genes, unweighted): of the patient effect with (1) the common component ĉ (mean of the effects of the four groups), (2) the mdx effect (the grouping by reads used in the main analysis), (3) the injury component n̂.
- **Differences**: d1 = r(1) − r(2), d2 = r(1) − r(3).
- **Resamples**: the stored `boot.npy` of the main analysis (1000 resamples; seed as recorded in `RUNLOG.tsv`) are used as they are. No new resampling. Within resample b, r(1), r(2) and r(3) are computed from ĉ, mdx, n̂ and the patient effect of that same resample, giving d1 and d2 of that resample. Because n̂ is built from the mdx of the same resample, (2) and (3) use the same resample of mdx. This is checked in the code and reported.
- **Check of reproduction** (before any difference is computed): the 18 corresponding rows of `02_direct_similarity.tsv` (three rows by three cohorts by two sets, `statistic = pearson`) are reproduced from the same arrays to four decimals for `value`, `lower` and `upper`.

### 9-3. Values reported

For 2 sets by 3 cohorts by 2 differences = 12 quantities:

- the point estimate (from the original effects, not resampled)
- the median of the 1000 resamples
- the 2.5th and 97.5th percentiles (computed as in the existing `pct`)
- the fraction of resamples in which the difference is above 0

The point estimates and resample medians of r(1), r(2) and r(3) are given in the same table. The same table with Spearman rank correlations is given alongside (not used for the reading). No correction for multiplicity. All 12 are reported.

### 9-4. Reading (fixed here)

For the difference of Pearson correlations, per cohort:

- lower limit of the interval above 0 and point estimate positive: "the common component is closer"
- upper limit of the interval below 0 and point estimate negative: "the comparator (mdx or n̂) is closer"
- otherwise: "withheld" (nothing is said about which is closer to the patients)

Summary for each combination of set and difference (four): only when all three cohorts have the same reading, other than withheld, is that reading the summary. Otherwise "withheld".

### 9-5. Limitations known in advance

- Resampled effects are noisier than the original effects, so correlations in the resamples are lower than the point estimates. This attenuation is expected to be larger for a single dataset (mdx, 7 vs 8) than for ĉ, which is a mean over four groups. The resample distribution of d1 can therefore be shifted in the direction that favours the common component. This is why the point estimate and the resample median are reported side by side. An interval that excludes 0 is treated as a necessary condition for reading "closer".
- The interval expresses the uncertainty from the sampling of animals and patients with the genes fixed. It does not include the uncertainty from the choice of genes (the core has 33 to 36 genes).
- ĉ is a mean over six datasets and mdx is one dataset. Because the mean is less noisy, d1 is not a comparison of "one mitochondrial model with mdx".

### 9-6. Stopping conditions

1. Any value of the existing table is not reproduced in the check of 9-2.
2. The numbers of genes in the three cohorts are not 36, 33, 36 (core) and 9405, 9195, 9354 (all genes).
3. The number of resamples differs between datasets, or the correlation cannot be computed in more than 5% of resamples.
4. Something cannot be computed as planned.

### 9-7. Output

- `analysis/posthoc/09_correlation_differences.py` (existing code is imported and not rewritten)
- `analysis/posthoc/09_correlation_differences.tsv` (long format; columns `scope`, `n_genes`, `cohort`, `quantity` (r_c, r_mdx, r_nhat, d_c_minus_mdx, d_c_minus_nhat), `statistic`, `value`, `boot_median`, `lower`, `upper`, `frac_boot_gt0`, `reading`)
- one line in `analysis/posthoc/RUNLOG.tsv` (item 9, resamples used, number of resamples, run time)
- a section for item 9 in `analysis/posthoc/RESULTS_posthoc.md` (English)
- Supplementary figure `FigureS10_correlation_differences` (png, pdf, tiff; a function added to `figures/make_supp.py`): panel a, core; panel b, all genes. Six rows per panel (three cohorts by two differences). Point estimate (filled diamond), resample median (open circle), 2.5th to 97.5th percentile interval (horizontal line), vertical line at 0. Horizontal axis "Difference of Pearson correlations", with "common component closer" on the positive side and "mdx / injury component closer" on the negative side. The reading (closer / withheld) at the right of each row. "POST HOC" mark at the upper left.

Results are committed; pushing the results waits for the PI's confirmation.

## Addition (version 1.3, 2026-12-19): items 10 and 11 — robustness of the correlation in the core; simulation of a target that carries only the injury component

By instruction document version 23 (response to external comments on the manuscript). The text of versions 1 to 1.2 (the sections above) is unchanged. The principles of section 0 apply as they are. New code and output go to `analysis/posthoc/`; existing code under `sim/` and `analysis/` is imported and not rewritten. This section is written and committed before execution, tagged `posthoc-plan-v1.3` and pushed. Until the push is done, nothing of items 10 and 11 is computed (no trial run, no partial computation, no look at results). Method and reading are not changed after execution; if a change is needed, work stops and is reported. Registered decisions, frozen results, existing tags and the numbers reported so far are unchanged.

### Stopping conditions (common to items 10 and 11)

1. Any existing value is not reproduced in the check of item 10 (10-2) or of item 11 (11-3).
2. The coefficient or the correlation cannot be computed in more than 5% of resamples or replicates.
3. The run of item 11 is likely to exceed 3 hours (estimated before the run from the time of about 20 replicates; this estimate does not look at results).
4. Something cannot be computed as planned.

## Item 10: robustness of the correlation in the core

### 10-1. Aim

The correlation between the common component and the patients in the core (Pearson 0.58, 0.73, 0.60) falls to 0.41, 0.35, 0.31 as a rank correlation. The analysis shows whether a few genes with large changes produce the Pearson values.

### 10-2. Definitions

- Cohorts, core genes, ĉ, patient effects, correlation (unweighted Pearson) and resamples (the stored `boot.npy`, 1000) are those of item 9. No new resampling.
- **Reproduction check (done first)**: r over all core genes agrees to four decimals with `r_c` (point estimate and interval) of `09_correlation_differences.tsv`.
- **(a) Leaving out one gene at a time**: the correlation without one core gene, for every gene (point estimates). The minimum and the maximum and the genes left out are given. For the gene whose removal gives the minimum (chosen by the point estimate and then fixed), the median and the 2.5th to 97.5th percentiles over the resamples are computed.
- **(b) Leaving out the genes with the largest changes in the mouse**: the correlation without the k core genes with the largest |ĉ| (k = 1, 3, 5). Point estimate, median over the resamples, interval. The genes are chosen by the point estimate of ĉ; patient data are not used.
- **(c) Leaving out the genes with the largest changes in the patients**: the correlation without the k genes with the largest absolute patient effect in that cohort (k = 1, 3). Point estimate, median, interval. The table states that the genes are chosen with the patient data.
- **(d) Agreement of direction**: the fraction of core genes for which ĉ and the patient effect have the same sign. Point estimate, median, interval. For reference, the same fraction over all analysis genes measured in the cohort.

### 10-3. Reading (fixed here)

Per cohort:

- all point estimates of (a) are positive, and the lower limits of the intervals of the minimum of (a) and of (b) with k = 3 are both above 0: "holds without the influential genes"
- otherwise: "depends on a few genes"

Only when the three cohorts have the same reading is that reading written as the summary; otherwise the reading is given per cohort. (c) and (d) are reported as values and are not used for the reading. How far the correlation falls is also reported as it is, without a criterion.

### 10-4. Limitations known in advance

- The interval expresses the uncertainty from the sampling of animals and patients with the genes fixed.
- A correlation without genes chosen for their influence is biased downwards. It is read as an indication of a lower bound.
- The core is an existing gene set defined in cultured cells; only those of its genes that are analysis genes and are measured in each cohort are used.

### 10-5. Output

- `analysis/posthoc/10_core_robustness.py`, `10_core_robustness.tsv` (long format: cohort, kind of analysis, genes left out, number of genes, point estimate, median, interval, reading)
- `tables/TableS16_core_robustness.tsv` (for the supplementary table: summary by cohort and kind of analysis, and the values of (a) for every gene)
- one line in `RUNLOG.tsv`, a section for item 10 in `RESULTS_posthoc.md` (English)

## Item 11: simulation of a target that carries only the injury component

### 11-1. Aim

In the real data, the coefficient of the common component and the coefficient of the injury component were strongly and inversely aligned across the held-out contrasts (correlation −0.94, slope −1.07). For a target whose true coefficient of the common component is 0, the analysis checks within the generative model whether the estimated coefficient of the common component shifts systematically when the coefficient of the injury component is varied.

### 11-2. Method

- The configuration is `sim/config_loo_v10.yaml` (40 conditions close to the measured values, 300 replicates each, `n_boot` 100, seed as in the configuration, seed of a replicate `SeedSequence([seed, cond])`).
- In `generate` of `sim/loo_sim.py`, `truth.b_mito` is also used to generate the mouse mitochondrial groups. Changing the configuration values alone cannot change the target only; therefore copies of `generate` and `one_rep` are placed in `analysis/posthoc/11_injury_only_target.py`, and the only change is the addition of scenarios for the human mitochondrial target (`hm`). The added scenarios have (coefficient of the common component, coefficient of the injury component) of the target equal to
  - (0, b): b = −0.5, 0, 0.5, 1.0, 1.5 (b = 0.5 is the existing `A0`)
  - (pi_h, b): the same five b (b = 0.5 is the existing `A`)
- Adding scenarios does not change the random draws (within a replicate the same gene-specific variation and the same measurement error are used). The five b are therefore paired within a replicate.
- The difference between the copy and the original code is kept in `analysis/posthoc/11_diff_from_loo_sim.txt`. The difference is to be only the added scenarios and the output of their summary.

### 11-3. Reproduction check (done first)

The existing quantities (`hm_A`, `hm_A0`, `hm_no18715_A`, `hm_no18715_A0` and the other columns written by the original `aggregate`) all agree to four decimals with the existing `sim/results/loo_v10.tsv`. If not, work stops.

### 11-4. Values reported

For the coefficient of the three cohorts combined (the quantity corresponding to `hm`) and for the quantity without GSE18715, for each b:

- mean and median of estimate − true value (the true value defined by the regression in the code), pooled over the 40 conditions and per condition
- fraction of replicates whose interval has its upper limit below 0, fraction with the lower limit above 0, fraction with the upper limit below 0.3 (the interval is that of the main analysis, the resampling interval combined with the analytical one)
- mean estimate of the coefficient of the injury component (with its true value)
- within a condition and a b, the correlation between the estimates of the coefficient of the common component and of the coefficient of the injury component (across replicates; median and range over the 40 conditions)
- across the five b, the slope of the mean estimate of the coefficient of the common component (change per unit of b; pooled, and the maximum and minimum over conditions)

### 11-5. Reading (fixed here)

For the scenarios in which the true coefficient of the common component is 0 (three cohorts combined):

- the absolute slope exceeds 0.10, or, for any b, the fraction of replicates whose interval does not contain 0 (upper limit < 0 plus lower limit > 0) exceeds 0.10: "also within the generative model, the estimate is pulled by the coefficient of the injury component"
- neither holds: "within the generative model, no shift"

0.10 is the PI's decision (the slope in the real data is −1.07; the nominal fraction of intervals not containing 0 is 0.05). The (pi_h, b) scenarios and the quantity without GSE18715 are reported as values and are not used for the reading.

### 11-6. Limitations known in advance

- The conclusion is limited to the generative model of this simulation and to the range of the 40 conditions. Discrepancies outside the model (a third component, non-linearity and so on) are not included.
- A result of "no shift" does not show that the sign of the coefficients in the real data has a biological meaning. A result of "pulled" does not show that all negative coefficients in the real data come from the estimation.

### 11-7. Output

- `analysis/posthoc/11_injury_only_target.py`, `11_diff_from_loo_sim.txt`, `11_injury_only_target.tsv` (summary, long format), `11_replicates.tsv.gz` (values per replicate)
- `tables/TableS17_injury_only_target.tsv` (for the supplementary table)
- Supplementary figure `FigureS11_injury_only_target` (png, pdf, tiff; a function added to `figures/make_supp.py`):
  - panel a: horizontal axis, true coefficient b of the injury component of the target; vertical axis, estimated coefficient of the common component (true coefficient 0). Mean (point) and 2.5th to 97.5th percentiles of the replicates (vertical line). Horizontal line at 0.
  - panel b: the same horizontal axis. Fraction with the upper limit of the interval below 0 and fraction with the lower limit above 0. Horizontal line at the nominal 0.025.
  - "POST HOC" tag at the upper left. Colours and typeface as in `figures/common.py`.
- one line in `RUNLOG.tsv` (seed, replicates, conditions, run time), a section for item 11 in `RESULTS_posthoc.md` (English)

Results are committed; pushing the results waits for the PI's confirmation.

## Addition (version 1.4, 2026-12-21): item 12 — the same arrays held in two GEO series

By instruction document version 25. The text of versions 1 to 1.3 (the sections above) is unchanged. The principles of section 0 apply as they are. New code and output go to `analysis/posthoc/`; existing code under `analysis/`, `pipeline/` and `sim/` is imported and not rewritten. This section is written and committed before execution, tagged `posthoc-plan-v1.4` and pushed. Until the push is done, nothing of item 12 is retrieved or computed (no retrieval of CEL files, no comparison, no fit, no correlation, no trial run, no look at results). Method and reading are not changed after execution; if a change is needed, work stops and is reported.

The handling is the same as in the two earlier cases (genotypes of GSE156267, sex in GSE43698). The registered decisions, the frozen results, the existing tags and the numbers reported so far are unchanged. Values that count the same arrays once are reported alongside, as a post hoc analysis (item 12). The wording is neutral: "the same arrays are held in two series" and "the values of the two series did not agree".

### Background (what was known to the PI when this plan was written)

- While the statement "GSE38417, no publication registered" of the manuscript was being checked, the 22 samples of GSE38417 (16 DMD, 6 controls) were found to be the same arrays as 22 of the 17 DMD and 6 control samples of GSE109178.
- What the PI had checked:
  1. The names of the CEL files (without the `GSM…_` prefix) of all 22 are present in GSE109178 (`MIDO-CTRL_Pos-1UP` to `6UP`, `MIDO-DMD_Pos-1UP` to `9UP`, `11UP` to `17UP`). Of the DMD and control samples of GSE109178, only `MIDO-DMD_Pos-10UP` is not in GSE38417.
  2. The age given in GEO agrees for 15 of the 16 DMD samples (`MIDO-DMD_Pos-1UP`: 5 years and 1.9 years).
  3. In three pairs (`CTRL_Pos-1UP`, `DMD_Pos-1UP`, `DMD_Pos-11UP`) the intensities of all 1,354,896 cells are the same. The file formats differ (text format in GSE38417, Command Console format in GSE109178). The content of the other 19 pairs had not been checked.
- The main analysis uses the processed values of GEO (series matrix). The processed values of the two series differ; in the frozen results the single-cohort coefficient of prediction 5 is 0.37 for GSE38417 (analytical interval −0.34 to 1.07) and 1.20 for GSE109178 (1.02 to 1.39).
- Values affected: the "three cohorts combined" value of prediction 5 (0.61, 0.37 to 0.85; the independent cohorts are two) and the correlation between the coefficients across the held-out contrasts (`E2_coefficient_correlations.tsv`; −0.94 over 17 contrasts).

### Stopping conditions

1. In any of the 22 pairs, at least one cell differs in intensity (12-3). → The table of 12-3 is made and work stops.
2. The comparison of 12-3 finds, besides the pair GSE38417 and GSE109178, the same array or the same sample among samples used in the analysis. → The table of 12-3 is made and work stops. (A match among samples not used in the analysis is recorded in the table and work continues.)
3. Any existing value is not reproduced in a reproduction check (check of the procedure in 12-4; 12-5; 12-6).
4. Something cannot be computed as planned. If only version C (12-4) cannot be run, work does not stop and the rule of 12-4 applies.

### 12-1. Aim

To check, for all pairs, the same arrays held in GSE38417 and GSE109178. To examine whether the same occurs in the other datasets used in the analysis. To show prediction 5 and the correlation across contrasts when the same arrays are counted once. To describe how the processed values of the two series differ.

### 12-2. What was known when this plan was written (points that cannot be decided without knowing results)

- The single-cohort coefficients of prediction 5 and their standard errors are in the frozen results (GSE6011: 0.2601, 0.0279; GSE38417: 0.3659, 0.3618; GSE109178: 1.2042, 0.0935). The combined value is the mean of the coefficients, so the combined values of versions A and B of 12-4 follow by arithmetic (A about 0.73, interval 0.64 to 0.83; B about 0.31, interval −0.04 to 0.67). Which of the two series to keep can therefore not be chosen without knowing the result.
- For this reason the reading (12-8) uses version C, which uses the processed values of neither series. Nobody had computed the values of version C when this plan was written.
- The correlations of 12-6 (any version) and the values of 12-7 had not been computed.

### 12-3. Comparison of arrays and samples

- **Retrieval**: the GEO supplementary files `GSE38417_RAW.tar`, `GSE109178_RAW.tar`, `GSE18715_RAW.tar` (GPL570), `GSE6011_RAW.tar`, `GSE1462_RAW.tar` (GPL96), `GSE18119_RAW.tar`, `GSE21189_RAW.tar` (GPL1261), into `analysis/posthoc/12_raw/` (not committed; added to `.gitignore`). List of files, sizes, md5 and time of retrieval in `12a_files.tsv`. A series without CEL files is recorded as such and work continues.
- **Reading the intensities**: the intensity of every cell is read whatever the CEL format (text, binary, Command Console), with `affyio::read.celfile` of R or the like. For each file: number of cells, md5 of the vector of intensities rounded to one decimal, scan date of the header.
- **Comparison 1 (GSE38417 and GSE109178)**: for the 22 pairs matched by name: number of cells that differ in intensity (compared after rounding to one decimal), largest absolute difference, correlation, scan dates, and the GEO records of the two series (group, age, sex). As a check that the comparison discriminates, the same values for pairs with different names (each file of GSE38417 with the file of GSE109178 that comes next in the order of names). "The same array" means that no cell differs in intensity.
- **Comparison 2 (all against all)**: among all files of one platform (within and between series), every pair with the same md5 of intensities.
- **Comparison 3 (records)**: for all datasets of `tables/dataset_roles.tsv` (human and mouse), from the sample records in `meta/parsed/`: names of supplementary files (without `GSM…_`), sample titles, BioSample and SRA accessions that agree across series. Relations between GEO series (SuperSeries, SubSeries) are also recorded.
- Series that are alone on their platform (GSE43698, GSE42986) and RNA-seq series have comparison 3 only.

### 12-4. Definition of the versions, and processing from the raw data (version C)

With two independent DMD cohorts (GSE6011, and the one set held in GSE38417 and GSE109178), three versions are made.

- **Version A**: GSE6011 and GSE109178 (processed values of GEO; the frozen fits are used as they are)
- **Version B**: GSE6011 and GSE38417 (the same)
- **Version C**: GSE6011 (frozen fit) and the same arrays processed once from the raw data

How version C is made:

- **Arrays**: the 23 CEL files of GSE109178 used in the contrast `GSE109178_DMD` (17 DMD, 6 controls; groups as in `ledger/samples.tsv`). 22 of them are the same arrays as GSE38417, so the files of either series give the same (checked in 12-3).
- **Processing**: RMA (background correction, quantile normalisation, median polish), with the standard Affymetrix CDF (`hgu133plus2cdf`) and `affy::justRMA` of R. If the Command Console format cannot be read, `oligo::rma` with `pd.hg.u133.plus.2` is used, and which was used is recorded. Normalisation uses these 23 arrays only.
- **Afterwards as in the main analysis**: probe sets to genes (the procedure of `human_array` in `analysis/p4/01_target_effects.R`, GPL570 annotation), `two_group(…, "array", s, "DMD", "CTRL")` (same covariates), fit of the target (`fit_target` of `analysis/p4/lib_p4.py`, with the stored ĉ, n̂ and resamples; no new resampling). The contrast is named `GSE109178_DMD_rma`.
- Existing code is not rewritten. If sourcing `01_target_effects.R` would run the production analysis, copies of the functions needed are placed in `analysis/posthoc/12c_effects_rma.R` and the difference from the original is kept in `12c_diff_from_target_effects.txt`. The difference is to be only the replacement of the input by the RMA matrix.
- **Check of the procedure (done first)**: when the series matrix of GSE109178 is given to the same copied functions, the frozen effects of `GSE109178_DMD` (`analysis/p4/real/effects/`) are reproduced to four decimals. If not, work stops.
- **If version C cannot be run** (a package cannot be installed, the CEL files cannot be read): version C is not made, the reason is reported, and 12-5 to 12-7 proceed with A and B only. No other processing method is substituted.

### 12-5. Prediction 5

- The method is the registered one (`lib_p4.pooled(fits, 'pn')`: mean of the coefficients of the non-specific injury component, analytical interval).
- **Reproduction check (done first)**: the combined value of all three is 0.6101 (0.3652 to 0.8549) and the single values are 0.2601, 0.3659, 1.2042, to four decimals.
- Combined value and interval of versions A, B and C for the main analysis. The single-cohort coefficient of version C (`GSE109178_DMD_rma`) is given together with its coefficient of the common component.
- Versions A and B are also given for every variant of the existing tables that carry the combined value of prediction 5 (`analysis/p4/real/results/sensitivity_predictions.tsv`, `analysis/posthoc/05_filter_sensitivity.tsv`, `08_prediction5_by_cohort.tsv`), from the frozen single fits, without refitting. Version C for the main analysis only.

### 12-6. Correlation across contrasts

- Defined as in E2 of `analysis/exploratory/explore.py` (Pearson, Spearman and slope between the coefficient of the common component and the coefficient of the injury component; three subsets).
- **Reproduction check (done first)**: with both rows included, Pearson is −0.744 (26 contrasts), −0.925 (15) and −0.943 (17).
- For version A (row of GSE38417 left out), version B (row of GSE109178 left out) and version C (the two rows replaced by the one row of `GSE109178_DMD_rma`): the values of the three subsets and the numbers of contrasts.

### 12-7. Differences between the values of the two series (description)

- The processing records of the series matrices (`!Sample_data_processing`, value type and so on) are copied as they are for the two series.
- For the 22 pairs, the per-sample correlation of the processed values (after the log2 handling of the main analysis; Pearson and Spearman over probe sets): GSE38417 against GSE109178, and each against RMA.
- Correlation and slope of the gene-level effects (DMD against control) between versions (`GSE38417_DMD`, `GSE109178_DMD`, `GSE109178_DMD_rma`; analysis genes common to the three). Median and quartiles of the standard errors of the effects, per version.

### 12-8. Reading (fixed here)

- The registered decision of prediction 5 (met) is unchanged. The value with all three is reported as registered.
- The reading with the same arrays counted once applies the registered criterion (lower limit of the interval > 0) to version C: "met also when the same arrays are counted once" or "not met when the same arrays are counted once".
- Versions A and B are reported side by side as values. If the lower limits of A and B differ in sign, the results must say so.
- If version C could not be run, no summary reading is given and A and B are shown side by side.
- 12-6 and 12-7 are reported as values, without a reading.

### 12-9. Limitations known in advance

- The processing of version C (RMA) differs from the rule of the main analysis, which uses the processed values of GEO. No other array dataset is reprocessed. Version C is a check for this one set.
- Independence from GSE6011 cannot be checked by comparing arrays (different platform); only the records are compared.
- The combined value of two cohorts is the mean of two coefficients of different size.
- The comparison is limited to the datasets used in the analysis. Matches with other GEO series are not examined.

### 12-10. Output

- `analysis/posthoc/12a_fetch_raw.sh`, `12a_shared_arrays.R` (or `.py`), `12a_files.tsv`, `12a_cel_inventory.tsv` (all files: series, GSM, name, format, number of cells, scan date, md5 of intensities), `12a_pairs.tsv` (the 22 pairs and the check pairs), `12a_matches.tsv` (matches of comparisons 2 and 3; header only if none)
- `12c_effects_rma.R`, `12c_diff_from_target_effects.txt`, `12c_effects/` (effects of `GSE109178_DMD_rma`), `12c_procedure_check.tsv`
- `12b_prediction5.py`, `12b_prediction5.tsv` (version by variant, with the rows of the reproduction check)
- `12d_contrast_correlations.tsv`, `12e_two_series.tsv`, `12e_data_processing.txt`
- `tables/TableS18a_shared_arrays.tsv` (22 pairs), `TableS18b_prediction5.tsv`, `TableS18c_contrast_correlations.tsv`, `TableS18d_two_series.tsv`
- One sentence of fact added to the `note` of GSE38417 and of GSE109178 in `tables/dataset_roles.tsv` (English, neutral).
- Lines added to `RUNLOG.tsv` (time of retrieval, number of files, versions of the R packages, results of the reproduction checks). The versions of the packages used are also added to the record under `env/`.
- A section for item 12 in `RESULTS_posthoc.md` (English, neutral).

Results are committed; pushing the results waits for the PI's confirmation.
