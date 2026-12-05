# Exploratory analyses added after the Phase 4 decisions

2026-12-04 (instruction document v11). **Everything in this directory was added after the confirmatory decisions were made and seen.** None of it was preregistered, none of it changes the confirmatory conclusions, and no decision rule is applied here as a test. The confirmatory results are frozen at tag `phase4-results-v1.2` (`analysis/RESULTS_phase4.md`).

- Code: `analysis/exploratory/explore.py` (E1–E4, E6, and the fits for E5), `analysis/exploratory/p3_age.R` (effects for E5).
- Output: `analysis/exploratory/results/`, run log `analysis/exploratory/explore.out`.
- Components, gene universe (10,230 genes), effects and bootstrap draws are exactly those of the confirmatory run. Coefficients are on the scale where the mean mouse mitochondrial-disease model equals 1. Mouse mitochondrial datasets are always fitted leave-one-out (component built without their own group).

## Summary: what reproduces in patients and what does not

| Part of the mouse common component | Human mitochondrial myopathy (3 cohorts) |
|---|---|
| Integrated-stress-response genes (Quirós 59-gene set; the 11 indicator genes) | **Reproduced.** Slope on the loading is positive in all three cohorts (0.30 [0.16, 0.45], 0.50 [0.26, 0.75], 0.16 [0.03, 0.31]); GDF15, TRIB3 are up in all three, FGF21 and ATF5 in two |
| DELE1-dependent genes (Lin 2024) | Weak / cohort-dependent (slope 0.05, 0.29, 0.01) |
| OXPHOS and mitochondrial-translation genes (positive loadings in mouse) | **Not reproduced.** Direction is inconsistent: slightly up in GSE43698, down in GSE129811 (83% of OXPHOS genes down) and in GSE1462 |
| The remaining ~9,600 genes (94% of the universe, mean loading 0.00) | **Not reproduced.** Slope is ≤ 0 in all three cohorts (−0.03, −0.17, −0.24); sign agreement 43–48% |
| Top-100 / bottom-100 loading genes | Top 100: 55–69% move in the mouse direction. Bottom 100: 31–53%, i.e. not reproduced, and in two cohorts they tend to move the opposite way |

The genome-wide coefficient of prediction 2 is therefore dominated by genes outside the stress-response programme, where the human cohorts do not follow the mouse component; the stress-response core itself is present in patients.

## E1. Gene-set-wise fit (`E1_gene_set_fits.tsv`)

For each dataset and gene set: weighted through-origin slope of the dataset's effect on the loading c̃ (weights 1/variance of the effect; interval = 2.5–97.5 percentiles over the 1,000 joint bootstrap draws of effect and loading), and the fraction of genes whose effect has the same sign as the loading. No errors-in-variables correction and no adjustment for n̂; this is a description of the relationship, not the registered estimator. Sets overlap; "Rest" is the genes in none of the six sets.

Slopes (sign agreement):

| Dataset | ISRmt (36) | DELE1-dep. (100) | OXPHOS (146) | Mito. translation (147) | Amino-acid met. (226) | One-carbon (18) | Rest (9,599) |
|---|---|---|---|---|---|---|---|
| Human mito GSE43698 | 0.30 (0.69) | 0.05 (0.62) | 0.21 (0.66) | 0.24 (0.63) | 0.03 (0.58) | 0.03 (0.38) | −0.03 (0.48) |
| Human mito GSE129811 | 0.50 (0.58) | 0.29 (0.68) | −0.45 (0.22) | −0.21 (0.25) | 0.12 (0.53) | 0.32 (0.69) | −0.17 (0.44) |
| Human mito GSE18715 | 0.16 (0.67) | 0.01 (0.52) | −0.03 (0.55) | −0.31 (0.39) | 0.05 (0.57) | 0.05 (0.69) | −0.24 (0.43) |
| Human internal contrast (mito vs dystrophy) | 0.39 (0.72) | 0.17 (0.75) | 0.41 (0.68) | 0.67 (0.85) | 0.27 (0.64) | 0.16 (0.44) | 0.12 (0.57) |
| Human DMD, 3 cohorts (range) | −0.01 to 0.10 | −0.01 to 0.16 | −1.03 to −0.41 | −0.89 to −0.24 | 0.01 to 0.44 | 0.09 to 0.40 | −0.58 to −0.10 |
| Myotubes, 3 inhibitors pooled | 0.46 (0.82) | 0.44 (0.88) | 0.02 (0.53) | 0.40 (0.60) | 0.38 (0.67) | 0.29 (0.50) | 0.20 (0.55) |
| Exercise training | 0.12 (0.69) | 0.10 (0.60) | **0.77 (0.83)** | 0.42 (0.82) | 0.21 (0.61) | 0.01 (0.44) | 0.21 (0.59) |
| Mouse mito, leave-one-out: Chchd10 / Cox10 | 2.62 / 1.40 | 2.60 / 1.42 | 0.48 / 1.67 | 0.93 / 1.83 | 1.82 / 1.52 | 2.27 / 1.37 | 0.44 / 0.53 |
| Mouse mito, leave-one-out: Twinkle GSE199201 / Polg CRA022003 | 0.50 / 0.51 | 0.44 / 0.49 | 0.46 / 0.10 | 0.43 / 0.23 | 0.48 / 0.40 | 0.66 / 0.73 | 0.18 / 0.16 |
| Mouse arrays: Twinkle GSE18119 / Polg GSE21189 | 0.09 / 0.05 | 0.09 / −0.01 | 0.05 / −0.51 | 0.16 / −0.04 | 0.07 / 0.15 | 0.03 / −0.06 | 0.02 / −0.04 |
| Mouse non-primary: mdx / denervation / C26 | 0.09 / 0.23 / 0.11 | 0.07 / 0.20 / 0.03 | −1.01 / −0.93 / −0.37 | −0.50 / 0.13 / −0.17 | −0.21 / 0.35 / 0.41 | 0.00 / 0.47 / −0.14 | −0.79 / −0.97 / −0.04 |

- Myotubes follow the mouse component in the stress-response sets (sign agreement 0.82–0.88) and not in OXPHOS.
- Exercise follows it in OXPHOS and mitochondrial translation and hardly in the stress-response sets.
- Dystrophies and the mouse non-primary models run against it in OXPHOS and in the rest of the genome.

## E2. Both coefficients of the two-component model (`E2_coefficients.tsv`, `E2_coefficient_correlations.tsv`)

All datasets with π_c (combined interval), π_n (analytic interval; bootstrap percentiles also given) and the one-component coefficient.

- **Across datasets, π_c and π_n are close to mirror images.** Pearson r = −0.94 over the 17 held-out contrasts (slope of π_c on π_n −1.07), −0.92 over the 15 human contrasts, −0.74 over all 26 independent contrasts including mouse.
- **Within each dataset the two estimates are also strongly negatively correlated over bootstrap draws** (r = −0.80 to −0.96 for all but one dataset). ĉ and n̂ correlate at 0.45 and have reliabilities 0.75 and 0.57; after the errors-in-variables correction the two regressors are nearly collinear.
- Consequently a dataset with a positive injury-like response gets a negative π_c of similar size (DMD GSE109178: π_n 1.20, π_c −1.07; FSHD 0.63 / −0.46; LGMD-R12 0.52 / −0.57), and a dataset with a negative π_n gets a positive π_c (exercise: −0.38 / 0.49; myotubes: −0.28 / 0.58).
- One-component coefficients are much closer to zero for the human data: mito cohorts −0.00, −0.01, −0.10; internal contrast 0.23 [0.11, 0.34]; dystrophies −0.17 to 0.03; myotubes 0.27; exercise 0.14.
- GSE38417: 6% of bootstrap draws give no coefficient, so the combined interval for π_c is unbounded.

## E3. Gene-level agreement (`E3_top_bottom100_genes.tsv`, `E3_top_bottom100_summary.tsv`, `E3_indicator_genes_human*.tsv`)

| Loading rank | Cohort | Measured | Same direction as mouse | Same direction and \|t\| > 2 | Opposite and \|t\| > 2 |
|---|---|---|---|---|---|
| Top 100 | GSE43698 mito vs control | 92 | 55% | 11% | 4% |
| Top 100 | GSE129811 | 83 | 69% | 22% | 0% |
| Top 100 | GSE18715 | 92 | 55% | 10% | 5% |
| Top 100 | GSE43698 internal contrast | 92 | 71% | 27% | 5% |
| Bottom 100 | GSE43698 mito vs control | 80 | 53% | 10% | 4% |
| Bottom 100 | GSE129811 | 71 | 31% | 0% | 28% |
| Bottom 100 | GSE18715 | 79 | 37% | 3% | 9% |
| Bottom 100 | GSE43698 internal contrast | 80 | 75% | 19% | 3% |

- All three cohorts in the mouse direction: 28% of the top-100 genes measured in all three (83), 9% of the bottom-100 (69). (About 43–47% of all genes have a positive log2 fold change in each cohort.)
- Indicator genes (log2 difference; * = 95% interval excludes 0): GDF15 +4.86*, +5.68*, +1.54* and TRIB3 +3.80*, +3.88*, +1.08* in GSE43698, GSE129811, GSE18715; FGF21 +2.01*, +6.87*, +0.48; ATF5 +1.81*, +2.14*, +0.55. In GSE42986 none of the 11 differs from 0. In the dystrophies GDF15 and FGF21 are flat (−0.67 to +0.21) while PHGDH, PSAT1, MTHFD2 and ASNS tend to be up; GDF15 is up in FSHD (+2.80*) and DM1 of GSE201255 (+1.66*). Full table for all 15 human contrasts in `E3_indicator_genes_human_wide.tsv`.

## E4. Patient-level fits (`E4_per_patient.tsv`)

Each patient minus the mean of that cohort's controls, fitted to (ĉ, n̂) with analytic intervals only (no bootstrap, no covariates, the same few controls shared by all patients of a cohort, so patients are not independent). Descriptive only.

- **π_c varies in sign between patients of the same cohort**: GSE43698 mito −0.39 to 0.22 (TK2: −0.39, −0.15, 0.17, −0.23; mtDNA deletion: −0.03, 0.22, 0.11, 0.12), GSE129811 −0.61 to 0.08, GSE18715 −0.38 to 0.14.
- **The size of the stress-response signal does not track π_c.** The four TK2 patients have the largest GDF15 increases (log2 +6.0 to +9.5) and three of them have negative π_c; the GSE129811 patient with the largest GDF15/FGF21 (+7.2 / +8.3) has the most negative π_c (−0.61) and the largest π_n (0.65).
- Dystrophy patients of GSE43698: π_c is negative in 13 of 14 (−0.77 to −0.14); the exception is GSM1068575 (0.16), the DMD sample with female-type expression.
- In GSE43698 the three mito patients whose registered sex disagrees with expression have π_c −0.39, 0.17, −0.03, within the range of the others.

## E5. Prediction 3 with other age covariates (post hoc sensitivity; `E5_prediction3_age.tsv`)

| Model for the GSE43698 internal contrast | π_c [interval] | Reading rule (for reference only) |
|---|---|---|
| Registered main analysis: GEO age + sex from expression | 0.35 [0.12, 0.58] | supported |
| Age at biopsy (Kalko 2014, Table 1) for the 8 mito patients, GEO age for the others, + sex | 0.33 [0.10, 0.58] | supported |
| No age covariate (sex only) | 0.36 [0.11, 0.60] | supported |
| No covariates | 0.36 [0.12, 0.62] | supported |

Four ages change (P2 3→4, P5 5→6, P6 7→9, P8 15→31). The age covariate has almost no influence. Biopsy ages are not available for the dystrophy patients.

## E6. Direction of OXPHOS and mitochondrial-translation genes (`E6_oxphos_direction.tsv`)

Median log2 difference of the OXPHOS set [bootstrap 2.5–97.5%]; mitochondrial translation behaves the same way.

| Class | Dataset: median [interval] |
|---|---|
| Mouse mito models | Cox10 0.31 [0.15, 0.47]; Twinkle GSE199201 0.12 [−0.08, 0.33]; Chchd10 0.10 [−0.03, 0.20]; Polg CRA022003 0.02 [−0.08, 0.11]; Twinkle GSE18119 0.02; **Polg GSE21189 −0.17 [−0.26, −0.07]** |
| Mouse non-primary models | mdx −0.23 [−0.39, −0.10]; denervation −0.22 [−0.29, −0.15]; C26 −0.15 [−0.28, −0.02] |
| Human mito | GSE43698 0.09 [−0.13, 0.34]; GSE18715 0.07 [−0.14, 0.28]; GSE42986 0.14 [0.01, 0.27]; **GSE129811 −0.13 [−0.32, 0.05]**; GSE1462 −0.15 [−0.47, 0.17] |
| Human dystrophy / other non-primary | GSE38417 −0.27; GSE109178 −0.22; GSE6011 −0.16; GSE43698 dystrophies −0.06; FSHD −0.52; LGMD-R12 −0.45; DM1 −0.30, −0.24; congenital DM 0.11 |
| Myotubes | pooled −0.01 [−0.06, 0.01]; oligomycin −0.09 |
| Exercise | **0.18 [0.10, 0.26]** (89% of OXPHOS genes up) |

- In the mouse mitochondrial models OXPHOS transcripts are unchanged or mildly **up**; in the mouse non-primary models and in most human muscle diseases they are **down**. OXPHOS and mitochondrial-translation genes therefore carry positive loadings in c̃ (89–93% positive, AUC 0.73–0.75), partly because n̂ (where they are negative) is subtracted.
- Exercise training raises the same genes. This is the main source of the positive coefficient in the negative control (prediction 7).

## E7. Gene-set concentration in components built without one group (`e7_loo_auc.py`, `E7_loo_gene_set_auc.tsv`)

Added 2026-12-05. The DELE1-dependent gene sets of Lin et al. 2024 were defined in the Chchd10 model (GSE273310), which is also one of the four groups of the component. The frozen results give the concentration of these sets in the loading of all four groups, and, for the component without the Chchd10 group, only under the earlier (v1.1) assignment of GSE156267 (`analysis/results/`: 0.836, 0.852, 0.897). E7 computes the same area under the curve for the loading c̃ built without each group in turn under the v1.2 assignment, with the 2.5 and 97.5 percentiles over 1,000 bootstrap resamples of the component. The run with all four groups reproduces the frozen values.

| Gene set (Lin 2024) | Genes in universe | All four groups | Without the Chchd10 group |
|---|---|---|---|
| Gastrocnemius, 98 | 79 | 0.909 [0.888, 0.916] | 0.866 [0.810, 0.877] |
| Tibialis anterior, 92 | 75 | 0.923 [0.905, 0.931] | 0.890 [0.845, 0.895] |
| Common, 69 | 54 | 0.974 [0.945, 0.982] | 0.932 [0.872, 0.943] |

The concentration falls by 0.03 to 0.04 when the model in which the sets were defined is left out, and stays high: the DELE1-dependent genes are concentrated in a component estimated only from the Cox10, Twinkle and Polg groups. The file also holds the other gene sets and the components without Cox10, without Twinkle and without Polg.

## Findings that bear on interpretation

1. **The two-component coefficient is not separately identified in practice.** π_c and π_n are near mirror images across datasets (r ≈ −0.9) and across bootstrap draws within a dataset. A positive π_c can arise from a negative n̂-like pattern (less "injury" than the comparison group, more OXPHOS), not only from the common component. This applies to prediction 3 (dystrophy as the comparison group), prediction 6 and prediction 7.
2. **The negative control fails for an identifiable reason**: the mouse common component contains a mitochondrial-biogenesis-like part (OXPHOS, mitochondrial translation up) that exercise training also induces.
3. **The stress-response core of the component is conserved in patients; the genome-wide pattern is not.** Slopes within the Quirós set are positive in all three cohorts and indicator genes are strongly induced, while the other 94% of genes contribute a slope ≤ 0.
4. **The internal contrast (prediction 3) is positive in every gene set, including "Rest" and OXPHOS**, and 13 of 14 dystrophy patients have negative patient-level π_c. The contrast reflects the dystrophy side at least as much as the mitochondrial side.
5. **Patient-level heterogeneity is large**, and the patients with the strongest stress-response induction (TK2) do not have the highest π_c.
6. The array datasets (mouse GSE18119, GSE21189; human GSE6011, GSE42986) give coefficients near zero in almost every analysis, consistent with compressed fold changes on arrays.
7. Age (E5) does not affect prediction 3; the sex covariate does (confirmatory sensitivity 22).

## Candidate figures

1. Forest plot of the five confirmatory coefficients with the 0 and 0.3 lines, with per-cohort estimates beneath predictions 2 and 5 and per-inhibitor estimates beneath prediction 6.
2. Scatter of π_c against π_n for all datasets (E2), coloured by class, with the −1 line; inset: bootstrap cloud for one dataset.
3. Heat map of gene-set-wise slopes (datasets × gene sets, E1), mouse leave-one-out on top, human below.
4. Indicator-gene heat map (11 genes × all mouse and human contrasts).
5. OXPHOS / mitochondrial-translation median log2 difference with intervals across all datasets (E6), ordered by class.
6. Scatter of loading against human log2 difference for the three mito cohorts, with the stress-response genes highlighted and the top/bottom-100 marked (E3).
7. Patient-level π_c against GDF15 log2 difference, by cohort and genotype (E4).
8. Sensitivity-analysis grid: predictions × 24 sensitivity analyses, coloured by reading.
9. Mouse leave-one-out coefficients (post hoc prediction 1) and the registered vs corrected group assignment of GSE156267.
10. GSE43698 sex-gene plot (XIST vs Y-linked genes) with registered sex, showing the five discordant samples.
