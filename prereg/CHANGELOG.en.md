> **English translation of `prereg/CHANGELOG.md`. The Japanese original is the authoritative version; if the two differ, the Japanese original prevails.** Translated 2026-12-04 from the version at tag `prereg-v1.2-clarified-2`.

# Change log of the preregistration

The preregistration (`prereg/PREREGISTRATION.md`) has not yet been committed. **The expression values of the validation (held-out) data have not been opened at the time of any version** (no between-group comparison, dimensionality reduction or plotting has been done; only quantification of the FASTQ files and the read counting and quality checks listed in Section 0). All changes of role were made before looking at the expression values.

| Date | Version | Change | Reason | Decided by |
|---|---|---|---|---|
| 2026-12-02 | 0.1 → 0.2 | Set the number of components to two (DELE1-dependent component, non-specific injury component). Fixed the roles of the data | Instruction document, versions 3 and 4 | PI |
| 2026-12-02 | 0.2 → 0.3 | Rewrote question (c) as "whether it is specific to primary mitochondrial dysfunction or is also shared by secondary dysfunction". Abolished the three-tier ordered test. Adopted GSE198229 for validation. Prediction 2 is decided by an interval. Module name changed to "common mitochondrial stress response" | Instruction document, version 5. No disease that could be placed in tier 3 was found in the literature (`ledger/tiers_proposal.md`) | PI |
| 2026-12-03 | 0.3 → 0.4 | Decided on proposal 1 for how the interval is obtained. Dele1+ +/+ and +/- are treated as the same group. Tibialis anterior made descriptive only. The genotype of the PRJEB73353 quadriceps is to follow the submitted file names. GSE198229 made sensitivity analysis only. The sex of GSM5966620 is to be the call from the reads | Response to the report on version 5. For PRJEB73353, the call could be made from reads specific to the transgene. In GSE198229, the sequencing batches were split between the controls and the mutant lines | PI |
| 2026-12-03 | 0.4 → 0.5 | **Replaced the main component, from the "DELE1-dependent component" to the "common component of primary mitochondrial dysfunction".** Changed the roles of the data as in the table below | Instruction document, version 6. So as not to narrow the story to a specific molecule | PI |

## Changes of role in version 0.5 (2026-12-03)

| Data | Up to version 0.4 | Version 0.5 | Were expression values seen? |
|---|---|---|---|
| GSE273310 gastrocnemius | Estimation (2×2 interaction) | Estimation (group Chchd10; G58R versus wild type in the Dele1+ group). The 2×2 interaction is a secondary analysis | As estimation data, the differential expression table of Dataset EV and the counts of the 6 control animals (estimation of variance) have been seen (Section 0) |
| GSE224780 (Cox10) | Validation (mouse, mito) | **Estimation** (group Cox10) + validation by leave-one-out | Not seen |
| GSE199201, GSE18119, PRJEB73353 quadriceps (Twinkle) | Validation (mouse, mito) | **Estimation** (group Twinkle) + validation by leave-one-out | Not seen (only quantification and the read counting of Section 0) |
| CRA022003, GSE21189 (Polg) | Validation (mouse, mito) | **Estimation** (group Polg) + validation by leave-one-out | Not seen (for CRA022003, quantification only) |
| GSE156267 (mdx), GSE217928 (denervation) | Estimation (non-specific injury component) | Estimation (the same). Handled by leave-one-out | The counts of the 4 sham animals of GSE217928 were used for the estimation of variance (Section 0) |
| GSE330085 (C26) | Validation (mouse, non-mito) | **Estimation** (non-specific injury component) + validation by leave-one-out | Not seen |
| PRJEB73353 extraocular muscle | Undecided | Not used | Not seen (read counting only) |
| GSE198229 | Sensitivity analysis only | Sensitivity analysis only (added as a group of mtDNA mutant lines; adapters trimmed and re-quantified) | Not seen (only quantification and quality checks) |
| GSE132234 (inhibitors on myotubes) | auxiliary | **Validation** (cell-intrinsic positive control) | Not seen |
| GSE221210 (endurance exercise training) | Not in the ledger | **Candidate for validation** (negative control). Awaiting confirmation by the PI | Not seen (quantification only) |
| Human cohorts | Validation | Held out (the role is the same) | Not seen |

## Decision criteria set after seeing the numbers (those stated explicitly in the preregistration)

- **Sex call from the reads (Xist threshold)**: At first Xist > 5 TPM was the condition for female, but on looking at the 27 samples of GSE273310 all the females came out as "unknown", so it was lowered to > 1 TPM.
- **Call of the PRJEB73353 transgene (number of marker reads)**: The lines that define "present" as "5 or more junction reads and 10 or more reads on the SV40 side" and "absent" as "0 junction reads and 1 or fewer reads on the SV40 side" were drawn after seeing the read numbers of the 23 samples. The distribution is split into 0–3 reads and 14 or more reads.
- **Narrowing of the targets of GSE198229** (the 30 samples of soleus, non-exercised) was decided from the metadata alone. The change of role (sensitivity analysis only) was decided after seeing the read names and the quality.

## Final check of the intervals for version 7 (recorded before the run. 2026-12-03)

The way the conditions are chosen (Latin hypercube, seed 20261221, 500 conditions, `sim/conditions_v7.tsv`), the simulation seed (20261222), the replicates (300), the group sizes and the definitions of the decisions were written in Section 21 of `sim/DESIGN.md` before the run.

## Version 0.5 → version 0.6 (2026-12-03, instruction document, version 7)

| Item | Change | Reason |
|---|---|---|
| Interval (W1) | For the coefficient of the common component, the combined interval (bootstrap resampling interval combined with the analytical interval), using the version with the modified error variance. Prediction 5 uses the analytical interval | Decision of the PI. Proposal 1 could not maintain coverage under the new design |
| Prediction 3 (W2) | Deleted the mouse side. Stated explicitly that "the common component is, by definition, what remains after removing the non-specific injury component, and specificity in the mouse is not tested". Wrote the order of estimation as formulas (Section 5.2) | Decision of the PI. The mouse side does not constitute a test of specificity |
| Prediction 1 (W3) | "Lower bound > 0" for each left-out group; met if it holds in 3 or more of the 4 groups. No interval is attached to the pooled mouse value. The correlation between the leave-one-out components is not used as evidence | Decision of the PI |
| Prediction 4 | Moved to secondary analysis (the number is left vacant) | Decision of the PI |
| Prediction 6 | The contrasts of the three inhibitors are pooled into one decision | Decision of the PI |
| Prediction 7 | Met if the upper bound of the interval < 0.3 | Decision of the PI |
| Negative control | Fixed as GSE221210. Added 20 rows to `ledger/samples.tsv` (the old version is `samples.v6.tsv`) | Decision of the PI |
| Proteome | Only PXD020181, as a descriptive secondary analysis | Decision of the PI |
| Hierarchical Bayes | Supplementary. The results for the human side (predictions 2, 3) are reported alongside | Decision of the PI |
| Input | GSE224780 and GSE330085 were quantified from FASTQ (not replaced with the authors' tables) | Item 2 of instruction document, version 7 |

- The results of the final check of the intervals (500 conditions × 300 replicates) are in `sim/RESULTS_v4.md`. There were no conditions with a false-positive rate above 0.10. The conditions with coverage below 0.90 were: the per-group coefficients of prediction 1 (many), prediction 2 (9), 5 (1), 6 (25). The method has not been reworked.
- **Passages written after seeing the numbers**: X1 in Section 17 (the read numbers of the 4 control samples of GSE224780 are low) and the line for its sensitivity analysis (excluding those below 1 million) were written after seeing the read numbers of the 12 samples. The line "SD of a 0.45" in X6 was written after seeing the simulation results (the real data were not seen).
- Changes of role: GSE221210 from "candidate for validation" → "validation (negative control)". EGAS00001004647 from unused → "only the proteome PXD020181, as a descriptive secondary analysis". The expression values of neither have been seen.
- Old versions: `prereg/PREREGISTRATION.v0.5.md`, `ledger/datasets.v6.tsv`, `ledger/samples.v6.tsv`.

## Version 0.6 → version 1.0 (2026-12-03, instruction document, version 8)

| Item | Change | Reason |
|---|---|---|
| X1 (GSE224780) | All 12 samples are used. Per-sample precision weights (limma's voom) were introduced into the estimation of the RNA-seq effects. Only genes that meet the criterion on the control-group counts (total of 30 or more, and 3 or more samples with 5 or more) are used for the Cox10 contrast. There are three sensitivity analyses (excluding the 4 samples below 1 million, removing Cox10, downsampling to a common depth) | Decision of the PI. The numbers of the criterion were decided after seeing only the read numbers of the 12 samples (per-gene counts were not seen) |
| Set of genes used in the analysis | A gene that does not meet the criterion in any one group is removed from all groups | Because an estimation in which the number of groups varies by gene has not been checked by simulation |
| X2–X7, V2–V9, the remaining 13 rows | The recommended proposals of version 0.6 were fixed as rules (Section 17) | Decision of the PI |
| Predictions 2, 3 | How the results are read: if the lower bound > 0, supported; if the upper bound < 0.3, there is no effect of meaningful size; if neither, it cannot be decided | Decision of the PI |
| Limitations (Section 9.1) | Stated explicitly that the false-positive rate of prediction 2 can be twice the nominal (0.050), and that coverage falls when the SD of a is 0.45 or more | Decision of the PI |

- Version 1.0 was committed after the PI's read-through and approval (with the one-point correction above). The hash, date/time and tag are in "Record of commits" at the end.
- Old version: `prereg/PREREGISTRATION.v0.6.md`.

### Correction at the time of approval (2026-12-04, PI)

- Replaced the criterion for including or excluding genes in Section 5.1. The criterion decided on the control group alone (total of 30 or more over the 6 control samples, and 3 or more samples with 5 or more) drops genes that are expressed for the first time in disease (Fgf21, Gdf15, etc.), so it is not used in the primary analysis and was moved to sensitivity analysis 16.
- The primary criterion is edgeR's `filterByExpr` irrespective of group in each dataset (`min.count = 10`, `min.total.count = 15`, `large.n = 10`, `min.prop = 0.7`, with `group` being the 2 groups of the contrast). Genes with low control counts are not excluded but are handled by the precision weights of `voom`. The genes used in the analysis remain the intersection across all groups.
- **This criterion was decided without seeing the per-gene counts.** What had been seen at the time of the decision was only the per-run read numbers, the mapping rates, the library strandedness, and the genes used for the sex call (Xist and 4 Y-chromosome genes).
- Before entering the estimation, the number of genes that passed the criterion is reported. If the intersection falls below 8,000, or if half or more of the 59 Quirós genes drop out, we stop without proceeding to the estimation.

## Record of commits

| Version | Tag | Commit | Date/time | SHA-256 of prereg/PREREGISTRATION.md |
|---|---|---|---|---|
| 1.0 | `prereg-v1.0` | `05d94b326f5727b313ce54423be39a5f0af51a69` | 2026-12-04T08:36:56+09:00 | `36783d19069ec45180a841f1cad93c896683e088a2407b7818d54b9f55cb2831` |
| 1.1 | `prereg-v1.1` | `e052cbb0b7fce56efa2dfe9864e33838aaaa01a2` | 2026-12-04T08:55:47+09:00 | `402e9ab2a94ef1bfdd1aa06a6b4f8e09d6f1aa44d77957474e223339f23e3414` |

- The repository was `git init`-ed on 2026-12-04 (it was not under git until then). Third-party files such as the quantification results, reference sequences, .sra, the executables in `env/`, and supplements and full texts of papers were excluded with `.gitignore`. The versions and sources of the reference sequences (`pipeline/config.sh`, `pipeline/00_reference.sh`, `pipeline/ref/gencode_M39/MD5SUMS`), the lists of runs (`pipeline/manifests/`) and the checksums (`pipeline/checksums/`) are included.
- The push and the external registration are done by the PI.

## Version 1.0 → version 1.1 (2026-12-04)

**A correction made at a time when no estimation of effects whatsoever had been done. However, it is a correction made after seeing the number of genes that passed the criterion and the pass status of some genes.**

### Course of events

1. Version 1.0 was committed (`prereg-v1.0`, `05d94b3`).
2. The "check before entering the estimation" of Section 5.1 of the preregistration was carried out (commit `cc625dd`, `analysis/02_filter.R`, `analysis/03_gene_universe.py`). The number of genes that passed `filterByExpr` per dataset was 8,763–16,976. The intersection of the 8 RNA-seq datasets was 8,149, and the intersection including the arrays was 7,870, which **met the stop condition (below 8,000).** Only 18 of the 59 Quirós genes remained, which **also met the other condition (half or more drop out).** We did not proceed to the estimation and reported to the PI.
3. There are two causes. (a) In PRJEB73353 (3'-end tag type, median read number 3.8 million), only 8,763 genes pass the criterion. If it is removed, the intersection becomes 10,237. (b) Of the 59 Quirós genes, 15 could not be matched to a one-to-one ortholog (pseudogenes and long non-coding RNAs, as well as old symbols such as GARS, SARS and WARS).
4. What was seen at this time: the number passing per dataset, the size of the intersection, the size of the intersection when the datasets were removed one at a time (and when the two datasets PRJEB73353 and GSE224780 were removed), the number remaining in each set, and in which data the 9 genes (Fgf21, Gdf15, Atf4, Atf5, Ddit3, Asns, Mthfd2, Psat1, Phgdh) passed the criterion. **Effects (between-group differences) have not been calculated in any data.**
5. The PI chose option 1 (removing PRJEB73353 from the primary estimation) and instructed the corrections below.

### Corrections

| Item | Change | Reason |
|---|---|---|
| PRJEB73353 | Removed from the primary estimation and moved to sensitivity analysis 17. The Twinkle group is GSE199201 and GSE18119 | Because it narrows the intersection to below 8,000. The method of estimation is not changed |
| Gene symbols | Corrected to the current symbols before matching (HGNC for human, MGI for mouse). A list of the corrected symbols is kept | Because there were genes that could not be matched owing to old symbols |
| List of marker genes | Added to the secondary analyses (Fgf21, Gdf15, Atf4, Atf5, Ddit3, Asns, Psat1, Phgdh, Mthfd2, Shmt2, Trib3; descriptive only, no tests) | Because genes that are expressed for the first time in disease do not remain in the intersection |
| Limitations | Added "Because the common component is defined on genes that are expressed in all models, genes that are expressed for the first time in disease are not included" | Same as above |
| Stop condition | "Half or more of the 59 Quirós genes" → "half or more of the Quirós genes that have a mouse counterpart" | Because some of the 59 have no mouse counterpart |
| Functional modules | Rewrote the "proposal" table of Section 12.2 into the sets actually used and their sources. No muscle-atrophy module is built | It was still a proposal in version 1.0 |

- Correcting the mouse symbols with MGI is the application of the PI's instruction ("the same processing for all modules and the lists from previous studies") to the sets written in mouse symbols (MitoCarta, Hallmark).
- The simulation was carried out with Twinkle as 3 datasets, and the case of 2 datasets has not been checked (written in the limitations of Section 9.1).
- Old version: `prereg/PREREGISTRATION.v1.0.md` (same content as tag `prereg-v1.0`).

## 2026-12-04 Instruction document, version 9 (freezing of the results of version 1.1, and the draft of version 2.0)

- The Phase 3 results as per version 1.1 were frozen at tag `phase3-prereg-v1.1` (`ab7ce33`). Prediction 1 is, under the rules of the preregistration, not met (undecidable because no interval was obtained). Subsequent analyses are in `analysis/v2/`.
- GSE156267 was regrouped by the genotype determined from the reads of Dmd exon 23 (8 wild type, 7 mdx; the 1 sample with no reads is excluded) (`analysis/v2/01_mdx_regroup.R`).
- The mouse analysis under the one-component design (post hoc analysis; `analysis/v2/results/`) and a simulation (`sim/RESULTS_v5.md`) were carried out.
- **Version 2.0 is at the draft stage** (`prereg/PREREGISTRATION_v2.0_draft.md`; the changes are in `prereg/CHANGES_v1.1_to_v2.0.md`). It is before the PI's approval and has not been committed. `PREREGISTRATION.md` remains version 1.1.
- The held-out data (human, GSE132234, GSE221210) have not been opened.

## 2026-12-04 Version 1.2 (instruction document, version 10. Before the PI's approval. The commit is after approval)

- **Course of events**: A correction made after seeing the Phase 3 results as per version 1.1 (prediction 1 not met / undecidable) and before opening the held-out data.
- **Decision of the PI**: The primary analysis is returned to the two-component design. The only change from version 1.1 is the correction of the group assignment of GSE156267. The draft of version 2.0 (one-component design) is not adopted (after the correction the two components are stable, and one component cannot distinguish the common component from a similar response). The draft files were kept, explicitly marked "not adopted".
- **Changes**:
  1. GSE156267: the genotype determined from the reads of Dmd exon 23 (8 wild type, 7 mdx; the 1 sample with no reads is excluded). The registered miR-133b genotype is not used. The genes used in the analysis go from 10,237 → 10,230.
  2. Prediction 1 is a post hoc analysis. The result as registered (not met / undecidable) and the result after the correction (4/4) are reported side by side.
  3. To the secondary analyses, a list of the coefficients under the one-component design (mouse and, in Phase 4, human). Stated explicitly that the one-component design cannot distinguish the common component from another, similar response.
  4. To the sensitivity analyses, 18 (n̂ built from the two models mdx and denervation), 19 (removing GSE156267), 20 (deciding predictions 2, 3, 6, 7 under the one-component design).
  5. A check by simulation under 40 conditions close to the observed values (`sim/RESULTS_v6.md`, Section 23 of `sim/DESIGN.md`), and an addition to the limitations based on it.
- The rules for the definition, decision and reading of predictions 2, 3, 5, 6, 7 have not been changed.
- The text of version 1.1 is `prereg/PREREGISTRATION.v1.1.md` (same content as tag `prereg-v1.1`).

## 2026-12-04 Pre-unblinding clarification (after the finalisation of version 1.2. Tag `prereg-v1.2-clarified`)

- **Time point**: After version 1.2 (tag `prereg-v1.2`, `9b96a5e`) was finalised and pushed to the remote. **The expression values of the held-out data (human, GSE132234, GSE221210) have been neither retrieved nor loaded.**
- **Trigger**: While preparing to run the Phase 4 code end to end on stand-in data, 7 points not settled in the text and 1 inconsistency within the text were found and reported to the PI.
- **Inconsistency in the text**: The internal contrast of prediction 3 was written as "8 mito versus 14 dystrophy", while Section 6 also said "the 3 CMD cases are not included in the internal contrast" (14 is the number including the 3 CMD cases). **This was noticed before opening, and by the PI's decision it was unified to 14 cases (8 UCMD, 3 CMD, 3 DMD).** The 11 cases with the 3 CMD cases removed were added as sensitivity analysis 21.
- **Decisions of the PI (8 points)**: As in the table of Section 18 of the preregistration (the number of individuals in the internal contrast, the covariates of prediction 3, the contrast of GSE43698, the input of the human RNA-seq, the rule for deciding whether processed array values are already log-transformed, sensitivity analysis 11 being not applicable, the contrasts of the descriptive cohorts, the definitions of the secondary analyses).
- **The rules for the definition, decision and reading of predictions 2, 3, 5, 6, 7 have not been changed.** The existing tags have not been re-tagged.

## 2026-12-04 Clarification before the decisions: sex in GSE43698 (tag `prereg-v1.2-clarified-2`)

- **Time point**: After producing the quality-check table of the held-out data, and **before running the decisions on the predictions, the secondary analyses and the sensitivity analyses** (`analysis/p4/02_phase4.py real` has not been run).
- **What was found**: In 5 of the 29 samples of GSE43698, the registered sex and the expression (XIST and Y-chromosome genes) disagree. Of these, 1 DMD sample (GSM1068575) is female-type.
- **Decision of the PI**: The primary analysis keeps all 29 samples and uses the sex called from expression as the covariate (score = XIST − the mean of 5 Y-chromosome genes; > 0.94 is female. The line was drawn after seeing the scores of the 29 samples). Sensitivity analyses 22 (registered sex), 23 (excluding the 5 samples) and 24 (excluding only GSM1068575) are added. It will be checked against Table 1 of the original paper, but the primary analysis is not changed by that result. Added to the limitations (Section 9.1).
- The PI approved the 3 points decided before seeing the values (how the PXD020181 protein ratio is computed, how individuals are defined in GSE42986, the handling of the authors' count tables). For the findings in the descriptive data, the samples are not excluded; the findings are noted.
- The rules for the definition, decision and reading of the predictions have not been changed.

## 2026-12-04 Freezing of the Phase 4 results, and exploratory analyses after the decisions (instruction document, version 11)

- The Phase 4 results (`analysis/RESULTS_phase4.md`, commit `914b19e`) were frozen with tag `phase4-results-v1.2`. They are not rewritten from here on.
- Exploratory analyses added after the decisions are kept apart in `analysis/exploratory/` (`RESULTS_exploratory.md`). They are not preregistered and do not change the confirmatory conclusions.
- Documents from here on are written in English. English translations of the preregistration and of this change log were added (`PREREGISTRATION.en.md`, `CHANGELOG.en.md`). The Japanese originals prevail.


## 2026-12-05 Check of the samples of sensitivity analysis 7 (no deviation; labelling made explicit)

- **What was checked**: the text of sensitivity analysis 7 reads "Exclude GSM8425985. Exclude GSM5966620 from GSE199201". Decision R reads "the case excluding G_Control_Rep2 of gastrocnemius is added to sensitivity analysis 7". The rows of the frozen sensitivity table are "7 without G_Control_Rep2" and "7 without GSM5966620"; the name GSM8425985 does not appear there.
- **Identity of the samples** (GEO SOFT file and the column names of Dataset EV7): GSM8425985 = G_Dele1neg_MutMTstress_Rep1 (Chchd10 G58R/+; Dele1-/- by title and EV7; only the GEO genotype field says Dele1+, which is the disagreement with the registration). G_Control_Rep2 = GSM8425968 (a Chchd10+/+; Dele1+ control; the sample with contaminating reads). **They are different samples.**
- **What was run**: all three exclusions were run as registered. GSM8425985 is not in the contrast that defines the component (6 G58R/+; Dele1+ vs 6 +/+; Dele1+), so excluding it changes neither the component nor the coefficients of the five predictions. This exclusion was run in the secondary 2 x 2 interaction analysis (24 -> 23 samples) and is in `analysis/p4/real/results/dele1_interaction.tsv` under `GSE273310_interaction_noGSM8425985` (`analysis/04_effects.R` line 59, `analysis/p4/02_phase4.py`). The exclusions of G_Control_Rep2 and of GSM5966620 were run as sensitivity analyses that rebuild the component and are in the sensitivity table.
- **Handling**: not a deviation from the preregistration. The frozen results are unchanged. No additional analysis was run. The notes of Supplementary Table 2 and Supplementary Fig. 4 now state that 7a is GSM8425968 and where the exclusion of GSM8425985 is reported.

## 2026-12-08 Plan of the post hoc analyses (instruction document, version 14)

- The plan of six post hoc analyses and four checks before submission was written in `prereg/POSTHOC_PLAN.md` (translation, `.en.md`) and tagged `posthoc-plan-v1` before execution. It is not a preregistration (it was written after the held-out data were opened and the decisions made). The registered decisions and the frozen results are unchanged. Code and output are in `analysis/posthoc/`.

## 2026-12-08 Plan of the post hoc analyses, version 1.1 (addition to instruction document version 14)

- "Item 8: genotype of miR-133b in GSE156267" was added to `prereg/POSTHOC_PLAN.md` (translation, `.en.md`) and tagged `posthoc-plan-v1.1` before execution. The text of version 1 is unchanged. Assignment; check by reads in the deleted region (rule fixed); three sensitivity analyses (covariate, miR-133b wild type only, knockout only). Registered decisions, frozen results and the handling of labels are unchanged.

## 2026-12-18 Plan of the post hoc analyses, version 1.2 (instruction document version 21)

- Following a comment of a co-author (the corresponding author), an analysis was added that shows as differences with intervals the correlations that Figure 4 shows side by side. "Item 9: differences between correlations" was added to `prereg/POSTHOC_PLAN.md` (translation, `.en.md`), tagged `posthoc-plan-v1.2` and pushed before execution. The text of versions 1 and 1.1 is unchanged.
- It was added after the held-out data had been opened and the decisions made (it is not a preregistration). The sets are the stress-response core genes and all analysis genes; the resamples are the stored ones of the main analysis; the reading is fixed in the plan.
- The registered decisions and the frozen results are unchanged. It adds no decision criterion to the registered predictions.

## 2026-12-19 Plan of the post hoc analyses, version 1.3 (instruction document version 23)

- Following external comments on the manuscript, two analyses were added. "Item 10: robustness of the correlation in the core" and "Item 11: simulation of a target that carries only the injury component" were added to `prereg/POSTHOC_PLAN.md` (translation, `.en.md`), tagged `posthoc-plan-v1.3` and pushed before execution. The text of versions 1 to 1.2 is unchanged.
- They were added after the held-out data had been opened and the decisions made (it is not a preregistration). Item 10 uses the genes, effects and stored resamples of item 9. Item 11 adds only scenarios for the target to a copy of `sim/loo_sim.py` and is run after the existing results have been reproduced. The readings are fixed in the plan.
- The registered decisions and the frozen results are unchanged. No decision criterion is added to the registered predictions.

## 2026-12-21 Plan of the post hoc analyses, version 1.4 (instruction document version 25)

- While the statement "GSE38417, no publication registered" of the manuscript was being checked, the 22 samples of GSE38417 (16 DMD, 6 controls) were found to be the same arrays as 22 of the 17 DMD and 6 control samples of GSE109178. The same arrays are held in two GEO series, and the processed values of the two series did not agree. "Item 12: the same arrays held in two GEO series" was added to `prereg/POSTHOC_PLAN.md` (translation, `.en.md`), tagged `posthoc-plan-v1.4` and pushed before execution. The text of versions 1 to 1.3 is unchanged.
- What the PI had checked at that time: (1) the names of the CEL files (without the `GSM…_` prefix) of all 22 are present in GSE109178, and of the DMD and control samples of GSE109178 only `MIDO-DMD_Pos-10UP` is not in GSE38417; (2) the age given in GEO agrees for 15 of the 16 DMD samples (`MIDO-DMD_Pos-1UP`: 5 years and 1.9 years); (3) in three pairs the intensities of all 1,354,896 cells are the same (the file formats differ). The content of the other 19 pairs had not been checked.
- It was added after the held-out data had been opened and the decisions made (it is not a preregistration). The handling is the same as for the genotypes of GSE156267 and the sex in GSE43698. The registered decision (prediction 5: met), the frozen results, the existing tags and the numbers reported so far are unchanged. Values that count the same arrays once are reported alongside, as a post hoc analysis.
- Which of the two series to keep cannot be chosen without knowing the result (the combined values follow by arithmetic); the plan therefore fixes that the reading uses a version that uses the processed values of neither series (the arrays processed once from the raw data by RMA).
