> **English translation of `prereg/PREREGISTRATION.md`. The Japanese original is the authoritative version; if the two differ, the Japanese original prevails.** Translated 2026-12-04 from the version at tag `prereg-v1.2-clarified-2`.

# Preregistration: Is the common component of primary mitochondrial dysfunction reproduced in human patients?

Version: 1.2 (2026-12-04; instruction document, version 10). A revised version built on version 1.1 (tag `prereg-v1.1`, commit `e052cbb`). Earlier versions are `prereg/PREREGISTRATION.v0.2.md` to `v1.1.md`. There are no undecided items (the list of fixed rules is in Section 17).

**Pre-unblinding clarification (2026-12-04; Section 18)**: After version 1.2 (tag `prereg-v1.2`) was fixed, and before looking at the expression values of the held-out data, the PI decided 8 points that had not been settled in the main text. The definitions of the predictions and the decision rules were not changed. The tag is `prereg-v1.2-clarified`.

**Clarification before the decisions (2026-12-04; Section 18.1)**: After the quality check of the held-out data, and before running the decisions on the predictions, the PI decided how to handle sex in GSE43698. The tag is `prereg-v1.2-clarified-2`.

**Position of this version (history)**

- **This is a revision made after seeing the mouse results obtained as specified in version 1.1 (Phase 3), and before opening the held-out data (human, GSE132234, GSE221210).** Of the expression values of the held-out data, nothing has been looked at other than the quantification and quality records (read counts, mapping rates, strandedness, and the genes used for sex determination).
- The results obtained as specified in version 1.1 were frozen at tag `phase3-prereg-v1.1` (`analysis/RESULTS_phase3_v1.1.md`). Under the rules of version 1.1, Prediction 1 was **"not met" (no interval was obtained for any of the 4 groups; no decision possible)**.
- While investigating the cause, it was found that the registered genotypes of GSE156267 (mdx) do not match the mdx mutation as seen in the reads (`pipeline/qc/LABELS_GSE156267.md`). Of the 4 samples registered as "Control", 2 carry the mutation, and of the 4 samples registered as "mdx", 2 do not.
- **The only changes from version 1.1 are the correction of the group assignment of GSE156267 and the statements that follow from it.** The main analysis remains the two-component design. The definitions, decision rules and reading rules of Predictions 2, 3, 5, 6 and 7 were not changed.
- **The draft of version 2.0 (a one-component design with the common component only; `prereg/PREREGISTRATION_v2.0_draft.md`) was not adopted.** There are two reasons. (1) When the group assignment was corrected, the two-component design became stable (reliability of the non-specific injury component 0.41 → 0.57; proportion of bootstrap resamples in which the coefficient could not be obtained 35–53% → 0%). (2) The one-component design cannot distinguish the common component from a different response that resembles it (a general injury response) (in simulation, human data that had no common component and only a general injury response were judged "positive" at an average rate of 0.85; `sim/RESULTS_v5.md`). The one-component design is placed in the secondary analyses and the sensitivity analyses.

**Key points of the design**: The main subject is the "common component of primary mitochondrial dysfunction". Four groups of mouse mitochondrial disease models are used for estimation, and validation is done by leaving out one group at a time. The human cohorts are held out.

**Points changed in version 1.2** (from version 1.1):

1. The contrast of GSE156267 was replaced with the genotypes determined from the reads at Dmd exon 23 (mdx 7 vs wild type 8) (Sections 3.1 and 4). As a result, the set of genes used in the analysis changes from 10,237 to 10,230 (Section 5.1).
2. Prediction 1 was made a post hoc analysis (Section 9). Both the result as registered ("not met" / no decision possible) and the result after the correction (4/4) are reported.
3. A list of the coefficients under the one-component design was added to the secondary analyses (Section 10).
4. Three items were added to the sensitivity analyses (items 18–20 of Section 11).
5. A simulation check under conditions close to the observed values was added (Sections 5.4, 9 and 9.1).
6. The disclosure (Section 0), the order of analysis (Section 16) and the list of rules (Section 17) were updated.

## 0. What has already been seen (disclosure)

- All of the metadata in the ledger (`ledger/`).
- Dataset EV7 (gastrocnemius) and EV8 (tibialis anterior) of Lin 2024: sample_information, the numbers of differentially expressed genes, `ancova_testing_results` (the DELE1-dependent genes, 98, 92 and 69 in common, were rebuilt using the criteria of that paper), and the length-scaled counts of the 6 control animals (used only to estimate the residual variance).
- Dataset EV9 (heart): sample_information and the numbers only.
- Expression values of the sources from which variances were borrowed: the 4 sham samples of GSE217928, GTEx v8 skeletal muscle, GSE47881 (45 pre-exercise), and GSE9676 (30 people). Used only to estimate the distribution of the variances (`sim/estimate_variance.py`).
- For the count_table of GSE156267, only the number of rows (830) and the header were looked at.
- Re-quantification of the 40 skeletal muscle runs of GSE273310: all 40 have been quantified (salmon 2.12.0, GENCODE M39). Mapping rate 81.2–93.7%. The correlation with the Dataset EV counts (log2, per sample) is Pearson 0.955–0.960 and Spearman 0.957–0.964, and for all 40 it is higher than the correlation with other samples (median 0.903–0.946). For sex, no sample came out opposite to the registered value (all 18 male samples are male; of the 22 female samples, 17 are female and 5 are "unknown" because Xist is at the female level and Y-chromosome genes are also slightly expressed). The cutoff for the determination was changed once after looking at 27 samples (Xist > 5 TPM → > 1 TPM). What was looked at was only the per-sample correlation with the EV counts and the genes used for sex determination (Xist and the Y chromosome).
- In the same 40 samples, reads spanning the G58R site of Chchd10 and the deletion site of Dele1 were counted (`pipeline/qc/CONTAMINATION_GSE273310.md`). What was looked at was only the sequences and numbers of the reads at these 2 sites.
- Quantification of mdx (GSE156267), denervation (GSE217928), and, for validation, GSE199201, GSE198229 (the 30 soleus, non-exercised samples) and CRA022003: all 82 have been quantified (`pipeline/qc/<dataset>_qc.tsv`). What was looked at was only the read counts, the mapping rates, the library strandedness, the breakdown of salmon's exclusions, and the genes used for sex determination (Xist and 4 Y-chromosome genes).
  - GSE156267 (16 samples): mapping rate 86.4–92.3%; all 16 determined to be male.
  - GSE217928 (16 samples): mapping rate 87.9–93.4%; all 16 determined to be male.
  - GSE199201 (8 samples): mapping rate 83.2–89.7%. **One sample registered as male (GSM5966620, K320E-skm 4) is female by the reads** (Xist 12.6 TPM; sum of the 4 Y-chromosome genes 0.03 TPM). The other 7 agree with the registration.
  - GSE198229 (30 samples): **the mapping rate splits into 87.0–89.5% for the controls (B6, 6 samples) and 71.8–77.2% for the 4 mutant strains (24 samples).** The difference is due to the proportion of fragments excluded because their alignment score was insufficient (controls 3.2–5.6%, mutant strains 16.8–21.7%). The cause has not been confirmed. All 30 determined to be male.
  - CRA022003 (12 samples): mapping rate 88.6–91.8%; 66-base paired-end reads; all 12 determined to be male.
- For PRJEB73353, the lengths and sequences of the beginning of the reads (about the first 30,000–90,000 reads of each file) were looked at. No quantification was done.
- In the 23 samples of PRJEB73353, reads containing the sequence on the CDS side of Twnk and reads containing the sequence specific to the transgene (a BamHI site and the SV40 poly(A) sequence joined immediately after the stop codon of Twnk) were counted (`pipeline/qc/GENOTYPE_PRJEB73353.md`). What was looked at was only the sequences and numbers of these reads.
- In the 30 samples of GSE198229, the read names (instrument, run, flow cell, lane), the indices, the read lengths, the proportion of reads containing adapter, the base qualities, and the proportion hitting 45S rRNA were looked at, in 200,000 spots each (`pipeline/qc/BATCH_GSE198229.md`). No between-group comparison of expression was done.
- No between-group comparison, dimension reduction or plotting of the validation data was done.
- **Added in version 0.5**:
  - Quantification of the 12 quadriceps samples of PRJEB73353 (settings for the 3'-end tag type). Mapping rate 86.0–87.9%; strandedness SF. What was looked at was only the read counts, the mapping rates and the strandedness.
  - Re-quantification of the 30 samples of GSE198229 after adapter trimming. All 30 have been quantified (`pipeline/qc/GSE198229_trimmed_qc.tsv`). The mapping rate is 91.3–92.4% for the controls and 90.2–92.4% for the 4 mutant strains, and the difference seen before trimming (87–90% vs 72–77%) disappeared. The proportion of reads from which adapter was trimmed is 12.1–17.6% for the controls and 34.4–39.7% for the mutant strains.
  - Quantification of the 20 samples of the negative control GSE221210 (a candidate at that time; endurance exercise training, quadriceps). All 20 have been quantified (steady-state trained 5 and untrained 5, and, for the 72-hours-later groups, trained 5 and untrained 5). Mapping rate 88.8–91.6%; single-end reads (strandedness SR); read counts 18.7 million–75.4 million; all 20 male by the reads.
  - For GSE132234, GSE221210 and each proteome source, only the metadata and the headers and numbers of rows of the tables were looked at (`ledger/additions_v6.md`).
- **Added in version 0.6**:
  - Quantification of the 12 muscle samples of GSE224780 (Cox10) (settings for 3'-end libraries). What was looked at was only the read counts, the mapping rates, the strandedness and the genes used for sex determination (`pipeline/qc/GSE224780_qc.tsv`). The mapping rate is 84.6–90.6% for 11 samples and 67.0% for 1 sample (GSM7032008, Ctrl Muscle 6). **Of the 6 controls, 4 have read counts of 120,000–620,000** (GSM7032004, 7032005, 7032007, 7032008; as registered in SRA). The remaining 2 controls have 6.3 million and 12.2 million, and the 6 KO samples have 2.4 million–16.5 million. Sex from the reads agrees with the registration for 9 samples and is "unknown" for the 3 controls with low read counts (both Xist and Y-chromosome genes are expressed).
  - Quantification of the 16 samples of GSE330085 (C26) (unified pipeline, paired-end). Mapping rate 74.4–82.6%; strandedness ISR; read counts 26.5 million–35.7 million (`pipeline/qc/GSE330085_qc.tsv`). Sex agrees with the registration for 15 samples; 1 sample (GSM9717698, registered as female) is "unknown", with Xist 0.33 TPM and Y chromosome 0.
  - The simulation for the final check of the intervals (500 conditions × 300 replicates; `sim/RESULTS_v4.md`). No real data were used.
- **Seen before version 1.1** (after the commit of version 1.0, as a check before estimation):
  - The number of genes that passed `filterByExpr` in each of the 8 RNA-seq datasets for estimation (8,763–16,976; PRJEB73353 is 8,763 and GSE224780 is 11,208), the intersection of the 8 (8,149), the intersection including the arrays (7,870), and the intersection when the datasets were removed one at a time.
  - For the 59 of Quirós, the 98, 92 and 69 of Lin 2024, and the 8 functional modules, the number remaining in the intersection and the number that passed in each dataset.
  - In which datasets the 9 genes Fgf21, Gdf15, Atf4, Atf5, Ddit3, Asns, Mthfd2, Psat1 and Phgdh passed the criterion (Fgf21 does not pass in GSE224780, mdx and C26; Gdf15 does not pass in mdx, C26 and PRJEB73353; the other 7 pass in all).
  - The first row of the gene-level table of GSE224780 (1 gene, the counts of the 12 samples) appeared on the screen when the column names were being checked.
  - **Effects (between-group differences) were not computed in any dataset.**
- (As of version 1.1) No between-group comparison, dimension reduction, plotting or component estimation was done for the data to be held out (the human cohorts, GSE132234, GSE221210) or for the mouse data moved to estimation (GSE224780, GSE199201, GSE18119, PRJEB73353, CRA022003, GSE21189, GSE330085).
- **Seen before version 1.2** (after the commit of version 1.1):
  - **All of the effects of the mouse data for estimation**, and all of the Phase 3 results obtained as specified in version 1.1 (Prediction 1, the components, the secondary analyses, the sensitivity analyses, the hierarchical Bayes model; `analysis/RESULTS_phase3_v1.1.md`).
  - For the 16 samples of GSE156267, the correlations between samples, the amounts of Myh3, Myh8 and Dmd, and the reads at the mutation site in Dmd exon 23 (`pipeline/qc/LABELS_GSE156267.md`).
  - The effects of GSE156267 with the corrected group assignment, the mouse results under the two-component design using them (leave-one-out is 4/4), and the mouse results under the one-component design (post hoc analysis; `analysis/v2/results/`).
  - The simulation of the one-component design (`sim/RESULTS_v5.md`) and the simulation of the two-component design under conditions close to the observed values (`sim/RESULTS_v6.md`). Neither used real data (the range of conditions of the latter was determined from the observed values in mouse).
  - **No between-group comparison, dimension reduction, plotting or component estimation was done for the data to be held out (the human cohorts, GSE132234, GSE221210).**

## 1. Questions

- (a) Even though the causal genes are diverse, is there a response common to the mouse models? Is it reproduced when one dataset is left out?
- (b) Is that common response also seen in human patients?
- (c) Is it specific to primary mitochondrial dysfunction, or is it shared by muscle diseases in which mitochondria are damaged secondarily?
- (d) To what extent does each model reproduce the common response, and which part is model-specific?

## 2. Definition of the components

- **Common component c**: the part common to the disease-vs-control effects of the mouse models of primary mitochondrial dysfunction.
- **Non-specific injury component n**: the part common to the disease-vs-control effects of mdx, denervation and C26 cachexia.
- The effect of gene g in model m is written as `a_m × c_g + b_m × n_g + model-specific variation + measurement error`. `a_m` and `b_m` are the coefficients of each model. The size of the model-specific variation serves as the index of the specificity of that model.
- **The common component is, by definition, "what remains after removing the non-specific injury component".** A response shared by both the mitochondrial models and the non-mitochondrial models goes to the n side and does not remain in c (the order of estimation and the formulas are in Section 5.2). Therefore, **in mouse, "whether the common component is specific to primary dysfunction" is not tested**. Specificity is tested only by the human internal contrast (Section 6).
- The words 「保護的」 and 「病的」 are not used in component names or in code.

## 3. Data and roles

The roles were fixed before looking at the expression values (the role column of `ledger/datasets.tsv`; `prereg/CHANGELOG.md`).

### 3.1 Mouse data used for estimation (the unit of leave-one-out is the group)

| Group | Data | Muscle and group sizes (ledger) | Platform | Contrast |
|---|---|---|---|---|
| Chchd10 | GSE273310 gastrocnemius | 6 vs 6 | RNA-seq | G58R/+ vs wild type within the Dele1+ group (+/+ and +/-) |
| Cox10 | GSE224780 | 6 vs 6 | RNA-seq | KO vs control |
| Twinkle | GSE199201 | tibialis anterior, 4 vs 4 | RNA-seq | K320E vs wild type |
| | GSE18119 | 3 vs 4 | Array (Mouse430_2) | Deletor vs wild type |
| (sensitivity analysis only) | the 12 quadriceps samples of PRJEB73353 | 6 vs 6 | RNA-seq (3'-end tag type) | Deletor vs wild type. Genotypes follow the submitted file names. **Not used in the main estimation** (version 1.1; because only 8,763 genes pass the criterion, which would narrow the intersection of all datasets to fewer than 8,000). The case in which it is put in the Twinkle group is examined in sensitivity analysis 17 |
| Polg | CRA022003 | tibialis anterior, 6 vs 6 | RNA-seq | mutant vs control |
| | GSE21189 | 5 vs 5 | Array (Mouse430_2) | D257A vs wild type. Systemic and 13 months old; not treated on the same footing as the muscle-specific models (note) |
| Non-primary (not primarily mitochondrial) | GSE156267 (mdx) | 7 vs 8 (version 1.2; as registered, 4 groups × 4) | RNA-seq | mdx vs wild type. **Genotypes are determined from the reads at the mutation site in Dmd exon 23** (note below) |
| | GSE217928 (denervation) | tibialis anterior, 4 vs 4 | RNA-seq | denervation vs sham |
| | GSE330085 (C26, pre-onset) | tibialis anterior, 8 vs 8 | RNA-seq | C26 vs sham |

- The Twinkle group consists of 2 datasets, GSE199201 and GSE18119 (version 1.1).
- **Group assignment of GSE156267 (version 1.2)**: the registered genotypes (Control, miR-133b-/-, mdx, mdx/miR-133b-/-, 4 each) are not used. The 7 samples in which all reads at the site of the mdx mutation (C→T in Dmd exon 23) are T are taken as mdx, and the 8 samples in which all are C are taken as wild type. The 1 sample with no reads at the site (SRR12454353) is excluded. The per-sample determinations are in `analysis/v2/mdx_genotype.tsv`, and the basis is in `pipeline/qc/LABELS_GSE156267.md`. **The registered miR-133b genotypes are not used** (nor are they included as a covariate; they have not been confirmed from the reads, and since the mdx registration does not match, they cannot be relied on). This group assignment was decided after seeing the results of the contrast as registered.
- Datasets with the same causal gene are left out together as the same group. The 3 non-primary (not primarily mitochondrial) models are also handled by leave-one-out.
- Dele1-/- animals are not used for estimating the common component.
- GSE198229 is for sensitivity analysis only (the case in which it is re-quantified after adapter trimming and added as a group of mtDNA mutant strains is examined). The sequencing batches are separate for the controls and the mutant strains (`pipeline/qc/BATCH_GSE198229.md`).
- The extraocular muscle of PRJEB73353 is not used. The tibialis anterior of GSE273310 is descriptive only.
- GSE273193 is a SuperSeries of GSE273310 and others and is not counted as independent data.

### 3.2 Data to be held out (expression values are not opened until Phase 4)

| Role | Data |
|---|---|
| Human mitochondrial disease | GSE43698 (mitochondrial 8), GSE129811 (0 months), GSE18715 (unpublished, with the origin of the controls unknown, and sex is also not matched between patients and controls. **The main results are always also reported with GSE18715 excluded**) |
| Human non-primary (not primarily mitochondrial) diseases | the dystrophy group of GSE43698 (14 cases), GSE6011, GSE38417, GSE109178, GSE115650, GSE184951 (pre-exercise), GSE201255, GSE202745 |
| Sensitivity analysis | GSE1462, GSE42986 |
| Positive control (cell-intrinsic) | GSE132234 (mitochondrial inhibitors applied to C2C12 myotubes; the contrast is in Prediction 6 of Section 9) |
| Negative control | Endurance exercise training of healthy mice: GSE221210 (quadriceps, treadmill for 4 weeks, steady-state trained 5 vs untrained 5; decided in instruction document version 7). Because GEO has no count table, it was quantified from FASTQ |

- **The human mitochondrial disease cohorts are not used at all for estimating the components.**
- Quantification from FASTQ and creation of count tables may be done before Phase 4. Between-group comparison, dimension reduction and plotting are not done.

## 4. Input

For RNA-seq, data reprocessed from FASTQ with the unified pipeline (salmon 2.12.0, GENCODE M39, `pipeline/`) are used. The 7 RNA-seq datasets used in the main estimation (GSE273310, GSE224780, GSE199201, CRA022003, GSE156267, GSE217928, GSE330085), PRJEB73353 for sensitivity analysis, and GSE221210 have been quantified. No dataset was replaced with the authors' table. The mouse arrays (GSE18119, GSE21189) are processed uniformly from CEL with RMA. For the human arrays, the processed values in GEO are used. For GSE132234, the 12 main samples are quantified from FASTQ (Phase 4). The software used for estimating the effects (limma and edgeR in R, and the reading of arrays) is placed in `env/` after the commit, and the versions are recorded.


- For sex, the registered value is used as the covariate. When there is no registration, or when it disagrees with the determination from the reads, the determination from the reads is used (GSM5966620 of GSE199201 is female by the reads; a sensitivity analysis excluding it is attached).
- **The criterion for determining sex from the reads (female: Xist > 1 TPM and a low sum of the 4 Y-chromosome genes) was decided after looking at the numbers.** With the initial Xist > 5 TPM, all females of GSE273310 became "unknown", so it was lowered to > 1 TPM after looking at 27 samples.
- **The criterion for determining the genotype of PRJEB73353 ("present" if there are 5 or more reads at the transgene junction and 10 or more on the SV40 side; "absent" if there are 0 reads at the junction and 1 or fewer on the SV40 side) was also decided after looking at the read numbers of the 23 samples.** The distribution is split into 0–3 reads and 14 or more reads, and the result does not change with the position of the cutoff.
- GSE224780 is a 3'-end library (single-end, 86 bases): the first 12 bases and the poly(A) and adapter are trimmed, and no length correction is done (`pipeline/01h_quant_3tag_single.sh`). **All 12 samples are used.** Because 4 controls have low read counts, they are handled with per-sample precision weights (Section 5.1). Gene inclusion follows the same criterion, irrespective of group, as for the other datasets.
- PRJEB73353 is a 3'-end tag type: only the cDNA side (62 bases) is used as single-end reads, the poly(A) and adapter are trimmed, and no length correction is done (`pipeline/01g_quant_3tag.sh`). Whether 9 bases of the 21-base side are a UMI has not been confirmed, and duplicates have not been removed.

## 5. Estimation method

### 5.1 Effect of each dataset

For each gene, the log2 difference of disease vs control (the effect) and its variance are obtained. The covariate is sex (only in datasets that contain both sexes).

- **RNA-seq**: the gene-level counts from salmon (length-scaled; NumReads for the 2 3'-end library datasets) are normalised with TMM and converted with limma's `voom` into log2 CPM and **observation-level precision weights**. The weights are determined by applying, to the mean–variance curve, the expected count determined from the read count of that sample, so they become smaller for samples with fewer reads. A weighted linear model (`lmFit`) is fitted, and the variances are shrunk across genes (`eBayes`; variance of the effect = residual variance after shrinkage × the coefficient determined from the design matrix). This is used in the same way for all RNA-seq datasets.
- **Arrays** (GSE18119, GSE21189): processed uniformly from CEL with RMA, then `lmFit` and `eBayes`. From probe sets to genes, for each gene the one probe set with the highest mean expression is selected.
- **GSE273310**: G58R/+ vs wild type using only the 12 Dele1+ animals (+/+ and +/- are the same group; a sensitivity analysis with zygosity as a covariate is attached).
- **Criterion for gene inclusion (RNA-seq; irrespective of group)**: for each dataset, edgeR's `filterByExpr` is used with the 2 groups of that contrast specified as `group`. The arguments are the defaults: `min.count = 10`, `min.total.count = 15`, `large.n = 10`, `min.prop = 0.7`. That is, genes are kept for which "the number of samples at or above the CPM corresponding to 10 counts (10 ÷ median read count × 1 million) is at least the number of samples in the smaller group, and the total over all samples is 15 counts or more". Because it does not matter which group the samples belong to, genes that are first expressed in disease are also kept.
- **GSE224780 (Cox10)**: all 12 samples are used, with the same criterion. Genes with low counts in the controls are not excluded and are handled with the `voom` precision weights. A criterion determined from the control group alone is not used (sensitivity analysis 16).
- **Set of genes used in the analysis**: genes that satisfy both (a) passing the above criterion in all 7 RNA-seq datasets used in the main estimation and (b) being measured on the 2 arrays (the intersection over all groups). **A gene that fails either is removed from all groups** (no estimation in which the number of groups varies by gene is done). For the target data (human, myotubes, exercise), the genes of this set that are measured in that dataset (for human, the one-to-one orthologs) are used.
- **Check before entering estimation**: the number of genes that passed the criterion in each dataset, the size of the intersection, the number with a one-to-one ortholog, and the numbers remaining in the intersection of the 59 Quirós genes, the 98, 92 and 69 genes of the previous study, and each functional module are reported. **If the intersection falls below 8,000 genes, or if half or more of those of the 59 Quirós genes that have a mouse counterpart (those with a one-to-one ortholog after the symbols are corrected) drop out, estimation is not started; the work is stopped and reported to the PI.** (The condition in version 1.0 was "half or more of the 59 genes". Because the pseudogenes and long non-coding RNAs among the 59 have no counterpart in mouse, the denominator was replaced.)
- This criterion was decided without looking at per-gene counts.
- **Version 1.2**: the check before entering estimation was completed in version 1.1 (intersection 10,237; 35 of the 49 of Quirós). When the group assignment of GSE156267 is replaced, the genes that pass the same criterion (`filterByExpr`, with `group` being mdx and wild type) change, and the intersection becomes **10,230**. The stopping condition is not met.

### 5.2 The components and the order of estimation

Notation: g is a gene, k = 1…K are the mitochondrial groups used for estimation, and j = 1…3 are the non-primary (not primarily mitochondrial) models.

1. **Group effect**: `g_k = simple mean of the effects of the datasets in group k`.
2. **ĉ and n̂ are made separately, at the same stage** (n̂ is not made first and then subtracted from the mitochondrial models).

   ```
   ĉ_g = (1/K) Σ_k g_kg            n̂_g = (1/3) Σ_j m_jg
   ```

   The ĉ at this stage still contains the non-specific injury component (`ĉ ≈ ā·c + b̄·n`).
3. **Error variance**: the slope that fits the effect of each group to the mean, `s_k = Σ_g g_kg·ĉ_g ÷ Σ_g ĉ_g²`, is obtained, and the variance is made from the residuals `g_kg − s_k·ĉ_g`. The same is done on the n̂ side.

   ```
   vc_g = (1/K) × (1/(K−1)) Σ_k (g_kg − s_k·ĉ_g)²        vn_g = (1/3) × (1/2) Σ_j (m_jg − s_j·n̂_g)²
   ```

   This form is used so that the differences in the coefficients a_k between groups are not counted as "error"; it includes both measurement error and model-specific variation (`vc_mode: scaled` in the code).
4. **The removal of n is done at the stage of the regression on the target data, simultaneously.** The effect y of the target data (variance v, weight w = 1/v) is regressed simultaneously on (ĉ, n̂).

   ```
   y_g = π_c·ĉ_g + π_n·n̂_g + residual
   (π_c, π_n)' = (X'WX − D)⁻¹ X'Wy       X = (ĉ, n̂), D = diag(Σ_g w_g·vc_g, Σ_g w_g·vn_g)
   ```

   D is subtracted to correct for the shrinkage of the coefficients caused by the errors in ĉ and n̂ (`coef` in `sim/loo_sim.py`). π_c is the "coefficient of the common component" and estimates `a_target ÷ ā` (the mean of the mouse mitochondrial disease models is 1). π_n is the "coefficient of the non-specific injury component".
5. **Written in the form of "obtaining c from the residual", the same thing is**: with `γ̂ = Σ w·ĉ·n̂ ÷ (Σ w·n̂² − Σ w·vn)` and `c̃_g = ĉ_g − γ̂·n̂_g`, π_c equals the coefficient of the regression of y on c̃ (`π_c = (Σ w·c̃·y) ÷ (Σ w·ĉ² − Σ w·vc − γ̂·Σ w·ĉ·n̂)`). That is, in terms of order it is the same as "make n̂ and ĉ separately → remove from ĉ the part that can be explained by n̂ → apply to the remainder", and step 4 does this in a single regression.
6. **When loadings are shown** (the enrichment in the secondary analyses, the model selection table), `c̃_g = ĉ_g − γ̂·n̂_g` with the weights set to 1 is taken as the loading of the common component.

The precision-weighted mean (steps 1 and 2) is a sensitivity analysis.

### 5.3 How the coefficients are applied

- **Mouse (Prediction 1)**: the mitochondrial groups are left out one at a time, ĉ and vc are made from the remaining 3 groups (n̂ uses all 3 models), and they are applied to each dataset of the left-out group. **The coefficient of a group is the mean of the coefficients of the datasets in the group. The decision is made per group** (Section 9). For the combined value of the 4 mouse groups, only the point estimate is shown, and no interval is attached.
- The non-mitochondrial models are also left out one at a time to make n̂, which is applied to the left-out model (descriptive only; not used for the decisions). In mouse after the group assignment was corrected, the coefficient could not be computed when denervation was left out (n̂ is from mdx and C26; the correlation between these 2 effects is −0.01). This is stated in the table.
- **Human, myotubes, exercise**: the (ĉ, n̂) made from all 4 mouse groups are applied.
- Multiple human cohorts are decided on the combined estimate (the mean of the coefficients), and the individual results are also reported.
- Groups with 2 datasets, such as Twinkle and Polg, are handled in the same way.
- For myotubes (Prediction 6), the effects of the contrasts of the 3 inhibitors are averaged into 1 effect, which is applied only once (because the control is shared; Section 9).
- The correlations between components estimated by leave-one-out are not used as evidence (they become 0.58–0.82 even when there is no common component; `sim/RESULTS_v3.md`).

### 5.4 Intervals (decided in instruction document version 7)

**Coefficient of the common component**: the bootstrap resampling interval and the analytical interval are combined.

```
lower limit = estimate − √( (estimate − 2.5% point of the bootstrap resampling)² + (1.96 × SE)² )
upper limit = estimate + √( (97.5% point of the bootstrap resampling − estimate)² + (1.96 × SE)² )
```

- Bootstrap resampling: in all the estimation and target data, individuals are resampled within each group, and everything from ĉ, n̂, vc and vn to the coefficient is redone. The regression weights (the variances of the effects of the target data) are fixed. In datasets with sex as a covariate, the resampling is done separately for each sex. The per-sample precision weights (Section 5.1) determined on the original data are kept attached to each sample, and the linear model is refitted at each resample. The number of resamples is 1,000. Resamples in which the coefficient could not be computed (the corrected denominator is 0 or less) are counted as −∞ for the lower limit and +∞ for the upper limit (if more than 2.5% fail, that side is "cannot be stated").
- SE: the sandwich variance with the score corrected (`se=True` of `coef`). The SE of a combined estimate is the square root of the sum of squares of the individual SEs ÷ the number of them.
- The error variance has the form of step 3 of Section 5.2.

**Coefficient of the non-specific injury component** (Prediction 5): the analytical interval (estimate ± 1.96 × SE).

**Final check of the intervals** (`sim/RESULTS_v4.md`; 500 conditions × 300 replicates not overlapping with those used so far; how the conditions were chosen and the seeds were recorded in Section 21 of `sim/DESIGN.md` before the run):

| Prediction | Coverage (minimum / 5% point / median) | Conditions below 0.90 (out of 500) |
|---|---|---|
| 1 (per group) | Chchd10 0.60/0.77/0.93, Cox10 0.59/0.76/0.93, Twinkle 0.49/0.63/0.84, Polg 0.53/0.68/0.90 | 147, 139, 383, 243 |
| 2 (3 cohorts combined) | 0.78/0.94/0.98 | 9 |
| 2 (without GSE18715) | 0.83/0.96/0.99 | 5 |
| 3 (internal contrast) | 0.94/0.97/0.99 | 0 |
| 5 (3 DMD datasets combined, analytical) | 0.90/0.93/0.96 | 1 (0.897) |
| 6 (3 inhibitors in myotubes combined) | 0.63/0.90/0.98 | 25 |
| 7 (exercise, true coefficient 0) | 0.95/0.98/0.99 | 0 |

- **The per-group coefficients of Prediction 1 have insufficient coverage as intervals for the value.** Prediction 1 is used only for the decision "lower limit > 0" and is not shown as an interval for the value of the coefficient (the false-positive rate and power are in Section 9).
- The conditions that fell below 0.90 for Predictions 2 and 6 are concentrated in the conditions where the SD of the per-group coefficients a is 0.45 or more (all 9 conditions for Prediction 2; 23 of the 25 conditions for Prediction 6). In the 376 conditions where the SD of a is 0.45 or less, Prediction 2 is 0.92 or more in all conditions. **When the variation of a is found to be large in the real data (when the leave-one-out coefficients differ greatly between groups), it is stated in the results that the intervals of the human and myotube coefficients may be too narrow.**
- The method was not rebuilt.

**Check under conditions close to the observed values** (version 1.2; `sim/RESULTS_v6.md`; 40 conditions close to the observed values in mouse × 300 replicates; the range of conditions and the seeds were recorded in Section 23 of `sim/DESIGN.md` before the run; the generative model and the method are the same as in the final check above, and only the group sizes were matched to the real data):

| Quantity | Observed value in mouse | Value in the 40 conditions (minimum / median / maximum) |
|---|---|---|
| Reliability of the non-specific injury component n̂ | 0.566 | 0.44/0.63/0.72 |
| Reliability of the common component ĉ | 0.748 | 0.50/0.72/0.80 |
| Correlation between ĉ and n̂ | 0.453 | 0.26/0.41/0.58 |
| SD of the leave-one-out coefficients of the 4 groups | 0.62 | 0.51/0.82/1.15 |
| Proportion of model-specific variation (mitochondrial datasets) | 0.56–1.02 (mean 0.77) | 0.70/0.96/4.83 |

| Prediction | Coverage (minimum / median) | Conditions below 0.90 (out of 40) |
|---|---|---|
| 2 (3 cohorts combined) | 0.820/0.975 | 5 |
| 2 (without GSE18715) | 0.847/0.980 | 2 |
| 3 (internal contrast) | 0.923/0.990 | 0 |
| 5 (3 DMD datasets combined, analytical) | 0.927/0.967 | 0 |
| 6 (3 inhibitors in myotubes combined) | 0.847/0.957 | 5 |
| 7 (exercise, true coefficient 0) | 0.970/0.988 | 0 |

- The 40 conditions lean toward the side where the SD of the coefficients and the proportion of model-specific variation are larger than the observed values (with this generative model, all of the observed values cannot be matched exactly at the same time).
- The conditions that fell below 0.90 for Predictions 2 and 6 are those where the SD of a is 0.55–0.69 and the SD of the leave-one-out coefficients is 0.84–1.15. **In the 16 conditions where the SD of the leave-one-out coefficients is 0.5–0.75, close to the observed value, the minimum is 0.967 for Prediction 2, 0.960 without GSE18715, 0.987 for Prediction 3, 0.947 for Prediction 5, 0.927 for Prediction 6, and 0.970 for Prediction 7.**
- The per-group coefficients of Prediction 1 are below 0.90 in 23–35 conditions (minimum 0.58).
- The proportion of bootstrap resamples in which the coefficient could not be computed is at most 0.003 in the world where there is a common component.
- The decision rules and the method were not changed.

The hierarchical Bayes model (with a between-dataset layer) is supplementary, and its human-side results (Predictions 2 and 3) are also reported. The coverage in the 40 conditions of instruction document version 6 was, on average, 0.93 for the human combined estimate, 0.97 for the internal contrast, and 0.42 for the mouse leave-one-out.

## 6. Specificity

- **Not tested in mouse.** The common component is, by definition, "what remains after removing the non-specific injury component", and a response also shared by the non-mitochondrial models goes to the n̂ side (Sections 2 and 5.2). In simulation as well, in a world where the 3 non-mitochondrial models have the common component to the same extent, the difference between the leave-one-out coefficients of the mitochondrial and non-mitochondrial models became "positive" at a rate of 55–87% (`sim/RESULTS_v3.md`, Section 2).
- **Human**: tested with the internal contrast of GSE43698 (mitochondrial 8 vs dystrophy 14; same platform, same institution) (Prediction 3). Age is included as a covariate. ~~The 3 CMD cases (disease type not stated) are not included in the internal contrast.~~ (**This sentence contradicted "dystrophy 14". It was noticed before unblinding and unified to 14 cases (including the 3 CMD cases). The 11 cases with the 3 CMD cases removed are sensitivity analysis 21. Item 1 of Section 18**) Sex is also included as a covariate (item 2 of Section 18). Because the components have been fixed in mouse and are only applied to the difference between the 2 human groups, the above problem does not arise.
- The coefficients of the common component in the leave-one-out of the non-mitochondrial models are shown as description.

## 7. Stratification (descriptive only)

The stratification by the strength of secondary mitochondrial involvement (`ledger/tiers_proposal.md`) is descriptive only. No test of order is done.

## 8. Relationship with DELE1 (secondary analysis)

- The degree of agreement between the common component and the interaction of the 2×2 of GSE273310 (Chchd10 G58R × Dele1 KO). The interaction term is estimated after the commit of the preregistration.
- Whether the DELE1-dependent genes of the previous study (Lin 2024) (gastrocnemius 98, tibialis anterior 92, common 69; `prereg/positive_control/lin2024_dele1_dependent.tsv`) are enriched among the top loadings of the common component.
- This is not made confirmatory.

## 9. Predictions

| # | Prediction | Decision |
|---|---|---|
| 1 | **(Post hoc analysis; version 1.2)** Reproduction in mouse: the coefficient of the common component estimated by leave-one-out is positive in the left-out mitochondrial disease group | For each left-out group, decide whether the lower limit of the interval of the coefficient > 0. Met in 3 or more of the 4 groups. No interval is attached to the mouse combined value. **The results have already been seen, and it is not counted as a confirmatory prediction** (note below) |
| 2 | Cross-species conservation: the coefficient of the common component estimated from all mice is positive in the combined estimate of the 3 human mitochondrial disease cohorts. The direction does not change when GSE18715 is excluded | Lower limit of the interval of the combined estimate > 0. And the point estimate of the combined estimate excluding GSE18715 is positive |
| 3 | Specificity (human): the coefficient of the common component is positive in the internal contrast of GSE43698 (mitochondrial 8 vs dystrophy 14) | Lower limit of the interval of the coefficient of the internal contrast > 0 |
| 5 | Positive control (cross-species projection): the coefficient of the non-specific injury component is positive in human muscular dystrophy (GSE6011, GSE38417 and GSE109178 combined) | Lower limit of the interval (analytical) of the combined estimate > 0 |
| 6 | Positive control (cell-intrinsic): the coefficient of the common component is positive for mitochondrial inhibitor treatment of myotubes (GSE132234) | Piericidin, antimycin and oligomycin (3 each, myotubes without transgene, 10 hours) vs the shared DMSO 3: **one decision on the 3 contrasts combined**: lower limit of the interval > 0 |
| 7 | Negative control: the coefficient of the common component is small for endurance exercise training of healthy mice (GSE221210, trained 5 vs untrained 5) | **Upper limit** of the interval **< 0.3** (on the scale where the mean of the mouse mitochondrial disease models is 1) |

- **How to read the results of Predictions 2 and 3**: if the **lower limit** of the interval **> 0, "supported"**. If the **upper limit** of the interval **< 0.3, "no effect of meaningful size"** (on the scale where the mean of the mouse mitochondrial disease models is 1). **If neither, "inconclusive".** When the lower limit > 0 and the upper limit < 0.3, write "supported; however, the effect is small (less than 0.3)". For Prediction 2, even if the lower limit > 0, it is "inconclusive" unless the point estimate of the combined estimate excluding GSE18715 is positive.
- **Handling of Prediction 1 (version 1.2)**: the following 2 are always reported side by side.
  - Group assignment as registered (rules of version 1.1): **"not met" (no decision possible)**. In all 4 groups, the coefficient could not be computed in 35–53% of the bootstrap resamples, and no interval was obtained (the point estimates are 1.17, 0.68, 0.39 and −0.08).
  - After the group assignment was corrected (version 1.2): **4/4**. Chchd10 1.41 [0.59, 2.07], Cox10 1.25 [0.80, 1.99], Twinkle 0.34 [0.03, 0.62], Polg 0.19 [0.04, 0.33]. The proportion of bootstrap resamples in which the coefficient could not be obtained is 0.
  - Because the correction was made after seeing the results, the latter is a post hoc analysis and does not constitute confirmation for question (a). The confirmatory predictions are the 5 predictions 2, 3, 5, 6 and 7.
- Number 4 (module composition) was moved to the secondary analyses (Section 10). The numbers are not renumbered.
- The mouse side of Prediction 3 was deleted (Section 6).
- Combining for Prediction 6: the effects (log2 differences) of the 3 contrasts are averaged for each gene into 1 effect, which is applied only once. The variance is pooled within the 4 groups (3 inhibitors + DMSO) and multiplied by (1/9 + 1/3). The bootstrap resampling is per group. The coefficient of each inhibitor is also reported.
- The coefficient of Prediction 7 is the coefficient of the common component itself (π_c of Section 5.2; the mean of the mouse mitochondrial disease models is 1).
- "Is it reproduced when left out" of question (a) is answered by Prediction 1 (the fit to the left-out group). The correlations between components estimated by leave-one-out are not used as evidence.

**False-positive rate and power in simulation** (`sim/RESULTS_v4.md`):

| Prediction | False-positive rate (maximum over the 500 conditions) | Power (minimum / 5% point / median) |
|---|---|---|
| 1 per group | 0.007, 0.007, 0.040, 0.010 (lower limit > 0 in the world with no common component) | 0.92 or more for every group |
| Decision of 1 (3 or more of the 4 groups) | **0.003** | 0.96/0.99/1.00 |
| 2 | 0.050 (human coefficient 0), 0.013 (world with no common component) | 0.90 or more when the human coefficient is 0.25 or more. At 0.10–0.15, from 0.33 (mean 0.92) |
| 3 | 0.047 | At a human coefficient of 0.25–0.30, from 0.81 (mean 0.98). Even at 0.30 or more, 0.46 and 0.78 in 2 conditions. At 0.10–0.15, from 0.09 (mean 0.65) |
| 5 | 0.063 | 0.95/1.00/1.00 |
| 6 | 0.053 | 0.92/1.00/1.00 (coefficient in myotubes 0.2–0.8) |
| 7 | 0.015 ("upper limit < 0.3" although the true coefficient is 0.3 or more) | 0.91/0.98/1.00 ("upper limit < 0.3" at a true coefficient of 0) |

- There was no condition in which the false-positive rate exceeded 0.10.
- In simulation, there was no replicate that became "not met" solely because of the accompanying condition of Prediction 2 (the point estimate is positive even when GSE18715 is excluded).
- The world with no common component is the case where "each group has only its own changes, independent of one another"; the case where there are changes shared by only 2 groups has not been checked.

**False-positive rate and power in the 40 conditions close to the observed values** (version 1.2; `sim/RESULTS_v6.md`):

| Prediction | False-positive rate (maximum over the 40 conditions) | Power (minimum / mean) |
|---|---|---|
| Decision of 1 (3 or more of the 4 groups) | 0.003 | 0.980/0.996 |
| 2 | 0.043 (human coefficient 0), 0.010 (world with no common component) | 0.880/0.988. 0.957 or more when the human coefficient is 0.25 or more |
| 3 | 0.030 | 0.423/0.911. At a human coefficient below 0.25, from 0.42 (mean 0.70–0.78); at 0.25–0.40, 0.967 or more; 0.657 in 1 condition at 0.40–0.60 |
| 5 | 0.043 | 0.993/0.999 |
| 6 | 0.030 | 0.997/1.000 |
| 7 | 0.005 ("upper limit < 0.3" although the true coefficient is 0.3 or more) | 0.967/0.991 |

- There was no condition in which the false-positive rate exceeded 0.10.

### 9.1 Limitations

- **Even under conditions close to the observed values, the intervals of Prediction 2 and Prediction 6 can be too narrow (version 1.2).** Of the 40 conditions, the coverage fell below 0.90 (nominal 0.95) in 5 conditions for Prediction 2 (minimum coverage 0.820), in 2 conditions for the combined estimate without GSE18715 (0.847), and in 5 conditions for Prediction 6 (0.847). All of these are conditions where the variation of the per-group coefficients is larger than the observed value (SD of the leave-one-out coefficients 0.84–1.15; the observed value is 0.62), and in the 16 conditions close to the observed value all were 0.90 or more. The false-positive rate is 0.043 or less in all conditions. **The values of the upper and lower limits of the intervals of Predictions 2 and 6 are read as possibly being somewhat narrow.** The reading "upper limit < 0.3" (no meaningful effect) can be lenient in this respect.
- **The estimates lean toward the side slightly smaller than the true value** (under conditions close to the observed values, the median of the estimates ÷ the true value is 0.89–0.99 for Prediction 2, 0.85–0.97 for Prediction 3, and 0.90–0.99 for Prediction 6).
- **Prediction 3 has insufficient power when the human coefficient is smaller than 0.25, even under conditions close to the observed values** (minimum 0.42).
- The generative model of the simulation does not reproduce the fact that the coefficients of the array datasets are nearly 0 (GSE18119, GSE21189), nor the fact that the effects of the 3 non-mitochondrial models are not aligned (correlations 0.44, −0.01, 0.18).
- **The group assignment of GSE156267 was determined from the reads, not from the registration (version 1.2).** Which of the registration and SRA is wrong cannot be known from public information. The miR-133b genotypes have not been confirmed, and miR-133b-deficient animals may be mixed into both the 7 mdx samples and the 8 wild-type samples. The case in which GSE156267 is removed is examined in sensitivity analysis 19.
- **The non-specific injury component is weak as a component common to the 3 models.** The correlations between the effects after the group assignment was corrected are 0.44 for mdx and denervation, −0.01 for mdx and C26, and 0.18 for denervation and C26. The reliability of n̂ is 0.57. The case in which n̂ is made from the 2 models mdx and denervation is examined in sensitivity analysis 18.
- **The SD of the mouse leave-one-out coefficients is 0.62, which exceeds 0.45** (X6). The intervals of the human and myotube coefficients may be too narrow.
- **Keeping the design of the main analysis (two components) was decided after seeing the mouse results.** The proposal to replace it with a one-component design (the draft of version 2.0) was also considered and was not adopted. The decision rules of Predictions 2, 3, 5, 6 and 7 have not been changed from version 1.1.

- **In GSE43698, the registered sex and the expression disagree in 5 of the 29 samples (clarification before the decisions; Section 18.1).** Of these, 1 DMD sample (GSM1068575) has a female-type expression, and the correspondence between samples and registration may be shifted. The correctness of the registered groups cannot be confirmed. For the same reason, uncertainty also remains in the registered ages. Predictions 2 and 3 both use GSE43698.

- **The false-positive rate of Prediction 2 can be 0.050, twice the nominal rate (0.025).** The maximum over the 500 conditions is 0.050 (when the human coefficient is 0). The maximum is 0.047 for Prediction 3, 0.053 for Prediction 6, and 0.063 for Prediction 5.
- **When the variation of the per-group coefficients a is large, the coverage of the intervals falls.** In conditions where the SD of a is 0.45 or more, the coverage of Prediction 2 fell to as low as 0.78 and that of Prediction 6 to as low as 0.63 (nominal 0.95). In the 376 conditions where the SD of a is 0.45 or less, Prediction 2 is 0.92 or more in all conditions. If, in the real data, the SD of the leave-one-out coefficients of the 4 groups exceeds 0.45, it is stated in the results that the intervals of the human and myotube coefficients may be too narrow (the decisions are not changed).
- **The intervals of the per-group coefficients of Prediction 1 have insufficient coverage as intervals for the value** (for Twinkle, below 0.90 in 383 of the 500 conditions). They are used only for the decision "lower limit > 0".
- Prediction 3 has insufficient power when the human coefficient is smaller than 0.25 (at 0.10–0.15, mean 0.65, minimum 0.09). "Inconclusive" does not mean "there is no effect".
- The properties of the reading "upper limit < 0.3" (Predictions 2 and 3) have been checked only with the exercise data (Prediction 7). In Prediction 7, the rate at which "upper limit < 0.3" occurred when the true coefficient was 0.3 or more was at most 0.015.
- For the world with no common component, only the case where "each group has only its own changes, independent of one another" was checked.
- **The common component is defined on the genes that are expressed in all the models (including the non-mitochondrial models). Genes that are first expressed in disease (Fgf21, Gdf15, etc.) do not pass the criterion in the controls or in the non-mitochondrial models, so they are not included in the common component.** Such genes are described in the list of marker genes (Section 10).
- The simulation was run with the Twinkle group as 3 datasets (including PRJEB73353). In the main estimation it is 2 datasets.
- The simulation does not include the precision weights and the gene inclusion criterion of Section 5.1 (it starts from the point where the effects and their variances are given). The low read counts of the controls of GSE224780 enter the intervals as a large variance of the Cox10 effect.

## 10. Secondary analyses (not made confirmatory)

- **Module composition** (former Prediction 4): whether the loadings of the common component (c̃ of Section 5.2) are concentrated in amino acid metabolism, one-carbon metabolism, and the common mitochondrial stress response (the 59 Quirós genes). Shown as description.
- **List of marker genes** (descriptive only, no test; version 1.1): fixed to the 11 genes Fgf21, Gdf15, Atf4, Atf5, Ddit3, Asns, Psat1, Phgdh, Mthfd2, Shmt2 and Trib3. For each dataset, a table is made of whether the gene passed the gene inclusion criterion (Section 5.1) and, if it passed, the size of the change (log2 difference) and the 95% interval (effect ± the 97.5% point of the t distribution × SE of the effect; degrees of freedom from `eBayes`). Arrays are put in the same table if the gene is measured. For the held-out data, the same table is made in Phase 4.
- **List of the coefficients under the one-component design** (descriptive only; version 1.2): the coefficients and intervals from regression on the common component ĉ alone are listed.
  - Formula: `π₁ = Σ w·ĉ·y ÷ (Σ w·ĉ² − Σ w·vc)`. ĉ, vc, the weights, the set of genes, and how the interval is made (the bootstrap resampling interval and the analytical interval are combined; `SE = √(Σ p²) ÷ (Σ w·ĉ² − Σ w·vc)`, `p = w·(ĉ·(y − π₁·ĉ) + vc·π₁)`) are the same as in the main analysis, with only the n̂ term removed.
  - Mouse: each mitochondrial dataset (the ĉ with that group left out is applied), the regrouped mdx, denervation, C26, PRJEB73353 for sensitivity analysis, and GSE198229. The values of the post hoc analysis are in `analysis/v2/results/coefficients_by_dataset.tsv` (denervation 1.52, C26 0.61, mdx 0.34; computed with a set of genes, 10,411, that differs slightly from that of the main analysis; to be recomputed with the set of the main analysis in Phase 4).
  - Phase 4: each human cohort (the 3 mitochondrial disease datasets, the dystrophy group of GSE43698, GSE6011, GSE38417, GSE109178, GSE115650, GSE184951, GSE201255, GSE202745; each as disease vs control), the internal contrast of GSE43698, myotubes, and exercise.
  - **The one-component design cannot distinguish the common component from a different response that resembles it (such as a general injury response that the mitochondrial models have in common).** In mouse as well, the coefficient for denervation (1.52) was equal to or greater than those of the mitochondrial groups. A positive coefficient in this list is not taken as evidence that there is a common component.
- **DELE1**: Section 8.
- **Model selection table**: a_m and b_m of each model, the proportion of model-specific variation, and the degree of reproduction for each functional module.
- **Protein layer**: only PXD020181 (muscle of human RIRCD, 3 patients vs 3 controls; the quantification table is in the supplement of the paper) is used, to describe whether the top genes of the common component move in the same direction. The other proteomes (the heart of Lin 2024, the mitochondrial fraction of Bond 2025) are not used.
- **Hierarchical Bayes model** (with a between-dataset layer; `sim/loo_bayes.py`): supplementary. For Predictions 2 and 3, the estimates and intervals are reported beside the results of the main method. Not used for the decisions.
- The stratification by secondary mitochondrial involvement, the 3 heart models (GSE273310 heart, GSE273187, GSE273192), the functional classes and same-gene pairs (`ledger/pairs.tsv`), the between-group comparison of the coefficients of the non-specific injury component, and the leave-one-out of the non-mitochondrial models are descriptive only.

## 11. Sensitivity analyses

1. Remove the Chchd10 group from estimation completely.
2. Remove the arrays (GSE18119, GSE21189) and estimate with RNA-seq only.
3. Estimate the common component both by the simple mean (main) and by the precision-weighted mean.
4. Add GSE198229 as a group of mtDNA mutant strains (re-quantified after adapter trimming; the 4 strains share the controls).
5. Include the zygosity of Dele1 (+/+, +/-; estimated from the reads) as a covariate. The breakdown in gastrocnemius is: controls +/+ 2 and +/- 4; G58R/+ +/+ 2 and +/- 4.
6. Exclude GSE18715 (always also reported for Prediction 2). Add GSE1462 and GSE42986.
7. Exclude GSM8425985 (GSE273310, the sample that disagreed with its registration). Exclude GSM5966620 from GSE199201.
8. Exclude the sex-chromosome genes.
9. Re-estimate the non-specific injury component from denervation only, mdx only, and C26 only.
10. Use the Dataset EV counts (GSE273310) and the GEO count tables as input.
11. For variances with no source to borrow from (Agilent 8x60K, mouse arrays), substitute values are used, and the cases with them multiplied by 0.5 and by 2 are attached.
12. Replace the module "common mitochondrial stress response" with Reactome R-HSA-380994 (27 genes).
13. Remove GSE21189 (systemic, 13 months old) from the Polg group.
14. For GSE224780: (a) exclude the 4 controls with fewer than 1 million reads (control 2 vs KO 6); (b) remove the Cox10 group from estimation (the set of genes used in the analysis is also rebuilt without GSE224780); (c) thin the 12 samples to a common depth (the NumReads of each sample are thinned with a binomial distribution to match the read count of the sample with the fewest reads among the 12; seed 20261230, once).
15. Replace the input of GSE132234 with the authors' count table. The comparison between the controls of the acute exercise experiment of GSE221210 (trained 5 vs untrained 5) is only reported alongside.
16. Filter the genes of GSE224780 with the old criterion determined from the control group alone (the sum of NumReads over the 6 controls is 30 or more, and 3 or more samples have 5 or more).
17. Put the 12 quadriceps samples of PRJEB73353 in the Twinkle group (simple mean of 3 datasets). The genes used in the analysis are the intersection of all datasets including PRJEB73353.
18. (Version 1.2) Make the non-specific injury component from the 2 models mdx (regrouped) and denervation. The set of genes used in the analysis is also rebuilt without C26.
19. (Version 1.2) Remove GSE156267 (the non-specific injury component is from the 2 models denervation and C26). The set of genes used in the analysis is also rebuilt without GSE156267.
20. (Version 1.2) Decide Predictions 2, 3, 6 and 7 under the one-component design (the formula of Section 10). The decision rules and reading rules are the same as in the main analysis. Prediction 5 is not included, because it is not about the coefficient of the common component.
21. (Pre-unblinding clarification; item 1 of Section 18) Remove the 3 CMD cases from the dystrophy side of the internal contrast of Prediction 3 (mitochondrial 8 vs the 11 cases of UCMD 8 + DMD 3).
22. (Clarification before the decisions; Section 18.1) In GSE43698, use the registered sex as the covariate.
23. (Same) Exclude from GSE43698 the 5 samples in which the registered sex and the expression disagree (mitochondrial 8 → 5, dystrophy 14 → 12).
24. (Same) Exclude from GSE43698 only GSM1068575 (DMD, female-type expression) (dystrophy of Prediction 3, 14 → 13).

- Item 11 is recorded as "not applicable", because the real data have no borrowed variances (item 6 of Section 18).
- "mdx only" of item 9 uses the regrouped mdx (version 1.2).
- The decisions of the main analysis are not changed on the basis of the results of the sensitivity analyses.

## 12. Functional modules

OXPHOS, mitochondrial translation, **common mitochondrial stress response**, one-carbon metabolism, amino acid metabolism, protein homeostasis, inflammation, muscle atrophy, muscle regeneration, fibrosis.

**The name "ISRmt" is dropped, and it is called the "common mitochondrial stress response"** (decision of instruction document version 5). The main set is the 59 genes of Quirós 2017, and the sensitivity analysis uses Reactome R-HSA-380994. Because the table of Quirós is not a set for which dependence on ATF4 was shown, the names ISR and ATF4 are not attached.

### 12.1 The two sets for the common mitochondrial stress response

| Candidate | Content | Number of genes | Overlap with the 98 of Lin | 92 | 69 |
|---|---|---|---|---|---|
| RNA-seq UP of Table S5 of Quirós 2017 (PMID 28566324) | Genes that go up in common under 4 kinds of mitochondrial stress (doxycycline, actinonin, FCCP, MitoBloCK-6) in HeLa cells, FDR 5% | 59 | 16 | 15 | 12 |
| Reactome R-HSA-380994 "ATF4 activates genes in response to endoplasmic reticulum stress" (Reactome version 98) | Targets of ATF4 under endoplasmic reticulum stress, and genes involved in their regulation | 27 | 5 | 4 | 4 |

- The list is `prereg/gene_sets/ISRmt_candidates.tsv`. The overlaps were counted after converting the human and mouse gene symbols uniformly to upper case (not a correspondence through the ortholog table).
- The 2 candidates have only 2 genes in common, ASNS and ATF3.
- **The table of Quirós is not "ATF4-dependent genes" as such.** Table S5 is "genes that change in common under the 4 kinds of stress", and dependence on ATF4 is shown for some genes in a separate experiment of the same paper (suppression of ATF4). A table of genes explicitly stated to be ATF4-dependent was not found in the supplement.
- Of the 27 in the Reactome set, 9 are exosome genes (EXOSC1–9), and it also includes genes that are not targets themselves, such as DCP2, DIS3, PARN, KHSRP and NFYA–C. Those that can be called targets of ATF4 are a subset, such as ASNS, ATF3, DDIT3, HERPUD1 and IGFBP1.
- Reactome separately has R-HSA-9840373 "Cellular response to mitochondrial stress" and R-HSA-9648895 "Response of EIF2AK1 (HRI) to heme deficiency" (contents not retrieved).

### 12.2 Sets used and their sources (fixed in version 1.1)

| Module | Set | Source and version |
|---|---|---|
| OXPHOS | MitoPathways "OXPHOS" | MitoCarta3.0 (sheet "C MitoPathways" of `Mouse.MitoCarta3.0.xls`) |
| Mitochondrial translation | Union of MitoPathways "Mitochondrial ribosome" and "Translation" | Same as above |
| Common mitochondrial stress response | RNA-seq UP of Table S5 of Quirós 2017 (59 genes). The sensitivity analysis uses Reactome R-HSA-380994 (27 genes) | Section 12.1 |
| One-carbon metabolism | MitoPathways "Folate and 1-C metabolism" | MitoCarta3.0. The cytosolic enzymes (Mthfd1, Shmt1, Psat1, Phgdh) are not included |
| Amino acid metabolism | Reactome R-HSA-71291 "Metabolism of amino acids and derivatives" | Reactome version 98 (`ReactomePathways.gmt`, human symbols) |
| Protein homeostasis | Hallmark "UNFOLDED_PROTEIN_RESPONSE" | MSigDB 2026.1.Mm (mouse Hallmark, `mh.all.v2026.1.Mm.symbols.gmt`) |
| Inflammation | Hallmark "INFLAMMATORY_RESPONSE" | Same as above |
| Fibrosis | Hallmark "EPITHELIAL_MESENCHYMAL_TRANSITION" | Same as above. Hallmark has no "fibrosis" set as such |
| Muscle regeneration | Hallmark "MYOGENESIS" | Same as above. It contains many genes of mature muscle and is not a set that specifically represents regeneration |

- **The muscle atrophy module is not made.** This is because there is no corresponding set in Hallmark or Reactome, and no list from the literature was specified in advance.
- The sets are those listed first in each row of the table of version 1.0. They were retrieved on 2026-12-04 (after the commit of version 1.0, before estimation). The source URLs and md5 values are in `meta/gene_sets/modules/SOURCES.md`.
- The overlaps between sets are left as they are.

## 13. Orthologs and gene symbols

- Orthologs are one-to-one only. Compara of Ensembl 116 (`ortholog_one2one`; `meta/orthologs/`). The number of genes removed is reported.
- **Gene symbols are corrected to the current symbols before the correspondence is made** (version 1.1).
  - Human symbols (the 59 of Quirós, the Reactome sets): using the HGNC list (`hgnc_complete_set.txt`, retrieved 2026-12-04), a current approved symbol is kept as is. Otherwise, if it corresponds to only one gene as a previous symbol (`prev_symbol`), it is corrected to that current symbol. If it is still not determined, it is corrected if it corresponds to only one gene as an alias (`alias_symbol`). If none of these applies, it is "no correspondence".
  - Mouse symbols (MitoCarta3.0, Hallmark): if it matches a GENCODE M39 symbol, it is kept as is. If it does not match, then using the MGI list (`MRK_List2.rpt`), if it corresponds to only one gene as a previous symbol or alias, it is corrected to that current symbol.
  - The 98, 92 and 69 of Lin 2024 are held as Ensembl gene IDs, so the correspondence is made by ID.
- The same processing is applied to all modules and to the lists of the previous studies, and the list of corrected symbols and of "no correspondence" is kept in `analysis/genes/symbol_fixes.tsv`.

## 14. What was removed

The test of specificity in mouse (the mouse side of Prediction 3; version 0.6). Module composition as a prediction (moved to the secondary analyses). The proteomes of Lin 2024 and Bond 2025. The progression-correlated component. Estimation of heteroplasmy and mtDNA deletions. Making the comparison of same-gene pairs and functional classes the main analysis. Using the words 「保護的」 and 「病的」 in component names and in code. Human data for estimation. The test of order of the 3 tiers. Making the DELE1-dependent component the main subject (moved to the secondary analyses in version 0.5). The extraocular muscle of PRJEB73353.

## 15. Terms and names in the code

`non_primary`: muscle diseases that are non-primary (not primarily mitochondrial). Used for the role in the ledger and in the simulation settings.

## 16. Order of analysis and stopping points

1. Fix and commit the preregistration (version 1.0, version 1.1; done).
2. Phase 3: estimate the components with the mouse data for estimation, and carry out the leave-one-out validation (Prediction 1) and the secondary analyses and sensitivity analyses that can be completed with mouse alone (the results as specified in version 1.1 are done; tag `phase3-prereg-v1.1`).
3. Fix and commit version 1.2 (tag `prereg-v1.2`).
4. Phase 4 (the held-out data are opened only this once):
   - Before opening, run the analysis code end to end on the estimation data alone, and bring it to a state in which nothing other than the input format needs to be touched.
   - First produce the quality check of the held-out data (read counts, detected genes, sex, correlations between samples). If exclusion of samples appears necessary, stop before seeing the results of the decisions and report to the PI.
   - Decide Predictions 2, 3, 5, 6 and 7 once only.
   - Carry out the secondary analyses (the model selection table, the list of marker genes, the concentration in functional modules, DELE1, the list of one-component coefficients, PXD020181, the hierarchical Bayes model) and the sensitivity analyses in the order of Section 11.

## 17. List of fixed rules (version 1.2; there are no undecided items)

The undecided items of version 0.6 were all decided in instruction document, version 8. For anything not written in the main text, this table is the rule.

| Symbol | Content | Rule |
|---|---|---|
| X1 | 4 controls of GSE224780 (Cox10) have low read counts | All 12 samples are used. Per-sample precision weights (Section 5.1). Gene inclusion by the criterion irrespective of group (Section 5.1). The sensitivity analyses are items 14 (three) and 16 (old criterion) of Section 11. Sex is the registered value |
| X2 | Number of bootstrap resamples in the main analysis | 1,000. Percentiles are rounded outward, and failed resamples are counted as outside the interval (Section 5.4) |
| X3 | Weights of the loading c̃ | Unweighted (1 for all genes) |
| X4 | Combining for Prediction 6 | The effects of the 3 contrasts are averaged and applied once. The coefficient of each inhibitor is only reported alongside |
| X5 | Coefficient of a group with multiple datasets | Mean of the coefficients of the datasets |
| X6 | Note on the variation of a | A note is added if the SD of the leave-one-out coefficients of the 4 groups exceeds 0.45. The decisions are not changed |
| X7 | Sex of GSM9717698 of GSE330085 | Registered value (female) |
| V2 | Input of the arrays (GSE18119, GSE21189) | From CEL with RMA (according to the ledger, both have RAW.tar). If they cannot be read, the processed values in GEO are used and this is recorded |
| V3 | Input of GSE132234 | The 12 main samples are quantified from FASTQ with the unified pipeline (Phase 4). The authors' count table is a sensitivity analysis. BAM15 is not included |
| V5 | How datasets within a group are combined | Simple mean (main). The precision-weighted mean is sensitivity analysis 3 |
| V6 | GSE21189 (systemic, 13 months old) | Kept in the Polg group (main). The case with it removed is sensitivity analysis 13. A note is added to the results table |
| V7 | Definitions in the model selection table | a_m and b_m are the leave-one-out π_c and π_n. Proportion of model-specific variation = (weighted sum of squares of the residuals − expected value of the measurement error) ÷ (weighted sum of squares of the effects − expected value of the measurement error). The expected value of the measurement error is the sum of weight × variance of the effect (= the number of genes) |
| V9 | Sensitivity analysis adding GSE198229 | The 4 strains are added as 1 group, and the case excluding the ANT1-deficient strain is also attached. The batch is not corrected, and a note is added to the results |
| Remainder of V1 | Comparison between the controls of the acute exercise experiment of GSE221210 (trained 5 vs untrained 5) | Not used for the decisions; only reported alongside |
| R | Sample with contamination (G_Control_Rep2 of gastrocnemius) | Used in the main analysis; the case excluding it is added to sensitivity analysis 7 |
| B | Disagreement between the registered sex and the determination from the reads | For "unknown", the registered value is used. Only for GSM5966620, which came out opposite, the determination from the reads is used |
| 7 | Set of genes | Section 5.1 |
| 9, 10 | Covariates and age in days of the non-mitochondrial models | Sex is the registered value or, if there is none, the determination from the reads. Age in days is not corrected for and is written in the table |
| 13 | Genes used for projection | All of the genes of the set of Section 5.1 that are measured in the target data (selecting only the top genes is not done) |
| 14, K | Compression of the size of change between arrays and RNA-seq | Not corrected. The case estimated with RNA-seq only (sensitivity analysis 2) is attached |
| 20 | Module sets | As in the table of Section 12.2 (fixed in version 1.1). Muscle atrophy is not made |
| 21 | Sex in the heart data | Registered value (descriptive only) |
| 22 | GSE1462 and GSE42986 | Only the estimate when they are added to the combined estimate of Prediction 2 is reported alongside; no decision is made |
| N | How to write the lower bound of what can be stated in human | Write "if the human coefficient is 0.25 or more, Prediction 2 can detect it with a probability of 0.90 or more. Prediction 3 is 0.8 or more in most conditions at 0.25–0.3 or more", and show the range across conditions in a table |
| Age | Age in the internal contrast (Prediction 3) | A first-order covariate. If there are samples whose per-sample age is not registered, it is not included, and this is stated |
| Orthologs | Source and version | `one2one` of Compara of Ensembl 116. The correspondence is made after the symbols are corrected to the current ones (Section 13) |
| PRJEB73353 | Removed from the main estimation (version 1.1) | Sensitivity analysis 17 |
| Marker genes | List of 11 genes (version 1.1) | Section 10. Descriptive only |
| GSE156267 | Group assignment (version 1.2) | mdx 7 vs wild type 8 determined from the reads at Dmd exon 23. The 1 sample with no reads is excluded. miR-133b is not used. No covariate (all 16 are male) |
| Prediction 1 | Handling (version 1.2) | Post hoc analysis. The result as registered ("not met" / no decision possible) and the result after the correction (4/4) are reported side by side |
| One-component design | Handling (version 1.2) | Secondary analysis (list of coefficients) and sensitivity analysis 20. Not used for the decisions of the main analysis |
| Model selection table | GSE156267 (version 1.2) | The regrouped contrast is used. For a model whose coefficient cannot be computed in the non-mitochondrial leave-one-out, write "cannot be computed" |
| Decisions up to version 0.6 | W1 (intervals), W2 (the mouse side of Prediction 3 deleted), W3 (Prediction 1 is per group), V1 (negative control), V4 (Prediction 7), V8 (proteome) | As in the main text |

**Criteria decided after looking at the numbers** (also recorded in `prereg/CHANGELOG.md`): the group assignment of GSE156267, making Prediction 1 a post hoc analysis, placing the one-component design in the secondary analyses, and sensitivity analyses 18–20 (all of the mouse effects and the Phase 3 results had been seen; the held-out data had not been seen); removing PRJEB73353 from the main estimation, the denominator of the stopping condition, and the list of marker genes (the numbers of genes that passed the criterion and the pass status of the 9 genes had been seen; the effects had not been seen); the cutoff for sex from the reads (Xist > 1 TPM); the number of transgene reads of PRJEB73353; "fewer than 1 million" for GSE224780 and the old criterion of sensitivity analysis 16 (for both, only the read counts had been seen; the per-gene counts had not been seen); and the "0.45" for the SD of a (the simulation results had been seen).

**If processing that departs from the preregistration becomes necessary, stop before executing it and report to the PI.**

## 18. Pre-unblinding clarification (2026-12-04; after version 1.2 was fixed, before looking at the expression values of the held-out data)

In the course of preparing to run the Phase 4 code end to end on stand-in data, points not settled in the main text, and 1 contradiction within the main text, were found. **The 8 points below were decided by the PI before looking at the expression values of the held-out data (human, GSE132234, GSE221210).** What had been seen at this point was only the GEO metadata, the ledger, the platform annotation (GPL13607), and the results of the end-to-end check on the stand-in data. **The definitions, decision rules and reading rules of Predictions 2, 3, 5, 6 and 7 were not changed.**

| # | Item | Decision |
|---|---|---|
| 1 | Dystrophy side of the internal contrast of Prediction 3 | **The 14 cases (UCMD 8, CMD 3, DMD 3) are the main analysis.** The main text wrote "mitochondrial 8 vs dystrophy 14" (Sections 3.2, 6 and 9) while also writing in Section 6 that "the 3 CMD cases are not included in the internal contrast". This was noticed before unblinding and unified to 14 cases (the simulations were also run with 14 cases). The 11 cases with the 3 CMD cases removed are added as **sensitivity analysis 21** |
| 2 | Covariates of Prediction 3 | Both age (first order) and sex. If age is missing for even 1 case, samples are not excluded; age is removed from the covariates, and this is recorded |
| 3 | Contrast of GSE43698 for Prediction 2 | Mitochondrial 8 (TK2 deficiency 4, large mtDNA deletion 4) vs control 4. Sex is used as a covariate. The 1 SUCLA2 case and the 2 cases of unknown genotype are not included |
| 4 | Input of the human RNA-seq | The authors' count tables are processed by the same procedure as for mouse (filterByExpr → TMM → voom → lmFit → eBayes). If they are not integer counts, they are converted to log2 and processed with limma's trend, and this is recorded |
| 5 | Determining whether processed array values are on a log scale | The same rule as GEO2R (if the 99% point > 100, or (maximum − minimum > 50 and the 25% point > 0), they are regarded as not on a log scale, and values of 0 or less are set to missing and log2 is taken) |
| 6 | Sensitivity analysis 11 (variances with no source to borrow from multiplied by 0.5 and by 2) | Recorded as "not applicable" for the real data (it is an item about the simulation settings, and the real data have no borrowed variances) |
| 7 | Contrasts of the cohorts used for description only | GSE201255: the 2 contrasts congenital DM vs paediatric controls and DM1 vs adult controls. GSE202745: the counts are summed per individual, and the individual is the unit. GSE42986 (sensitivity analysis 6): duplicates of the same individual are averaged per individual |
| 8 | Definitions in the secondary analyses | "Degree of reproduction for each functional module" in the model selection table = the correlation between the effect and the loading c̃ over the genes of the module. "Top genes" in the protein layer = the top 5% and the bottom 5% of the loading c̃ |

**Details of "if they are not integers" in item 4** (decided before looking at the values, in order to implement the PI's decision): take log2(value + 1), exclude only genes that are 0 in all samples, then `lmFit` → `eBayes(trend = TRUE)`. Per-sample precision weights are not attached (weight 1). The datasets to which this applied are recorded in the quality table.

**Other things that had been decided before looking at the values** (those that were in the code at the time of the end-to-end check on the stand-in data):

- GSE129811 has no registered sex, so the sex covariate is not included. The matching between patients and controls is not used. GSE109178 has no registered sex for the controls, so the sex covariate is not included (in accordance with "when both sexes are registered" of Section 5.1).
- For the probes of the human arrays, those that correspond to only one gene are used, and for each gene the one probe with the highest mean value is selected (the same as for the mouse arrays).
- The strata of the bootstrap resampling for Prediction 3 are group × sex. When a covariate can no longer be estimated in a resample, the minimum-norm solution is used.

### 18.1 Clarification before the decisions: sex in GSE43698 (2026-12-04)

**Time point**: after the held-out data were retrieved and the quality check tables (read counts, detected genes, sex genes, correlations between samples, gene correspondence) were produced. **The decisions on Predictions 2, 3, 5, 6 and 7, the secondary analyses and the sensitivity analyses have not been run** (the script that applies the components, `analysis/p4/02_phase4.py real`, has not been run; the tables of the effects for each contrast have been made, but they have not been applied to the components and their contents have not been looked at).

**What was found**: in 5 of the 29 samples of GSE43698, the registered sex and the expression of the sex genes disagree.

| Sample | Group | Registered | Expression |
|---|---|---|---|
| GSM1068588 | TK2 deficiency | male | female |
| GSM1068590 | TK2 deficiency | male | female |
| GSM1068593 | large mtDNA deletion | male | female |
| GSM1068575 | DMD (4 years old) | male | female |
| GSM1068573 | CMD (14 years old) | female | male |

**Decision of the PI (before seeing the results of the decisions)**:

- **Main analysis**: all 29 samples are kept, and the sex determined from expression is used as the covariate ("when it disagrees with the registration, the determination from the data is used" of Section 5.1 is applied to the human arrays as well).
- **Criterion for the determination**: score = value of XIST − mean of the values of the 5 Y-chromosome genes (RPS4Y1, DDX3Y, KDM5D, UTY, EIF1AY) (log2 intensity; for each gene, the probe with the highest mean value). **A score > 0.94 is female, and otherwise male.** The scores of the 29 samples split into 2 modes, −3.62 to −2.72 (16 samples) and 4.60 to 7.51 (13 samples), with no values in between. 0.94 is the midpoint between the 2 modes. This cutoff was drawn after looking at the scores of the 29 samples.
- **Three items are added to the sensitivity analyses** (items 22–24 of Section 11): use the registered sex / exclude the 5 disagreeing samples / exclude only GSM1068575.
- **Check that does not use expression**: the per-patient sex, age and genotype in Table 1 of the original paper (Kalko 2014, PMC3937154) are compared with the GEO registration and with the sex from expression. The main analysis is not changed on the basis of the result.
- **Three points decided before looking at the values (approved by the PI)**: (1) The ratio for PXD020181 is log2((mean of the patients + 1) ÷ (mean of the controls + 1)). UniProt accession numbers are mapped to gene symbols with the HGNC table. (2) For the individuals of GSE42986, entries with the same diagnosis part of the title, sex and age are taken to be the same individual. (3) The authors' count table (mouse) of sensitivity analysis 15 is processed with the same voom as the unified pipeline even if it is not integer (item 4 of Section 18 is a decision about the human tables).
- **Findings in the data for description** (patient 12 of GSE202745 has 970,000 reads; 2 FSHD samples of GSE115650 have low correlations between samples; GSM3186672 has a disagreement between the registered sex and the expression) are noted without exclusion.
- The definitions of the predictions, the decision rules and the reading rules were not changed.
