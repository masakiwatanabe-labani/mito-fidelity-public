# Check before public release (instruction v16)

Date: 2026-12-09. Repository: `masakiwatanabe-labani/mito-fidelity` (private at the time of the check). Checked at commit `3a91e12` (= `origin/main`), 1,189 tracked files, 230.6 MB, 28 commits, 9 tags. This file reports; nothing was corrected.

## Summary

**The stop condition of the instruction applies.** Two kinds of tracked material need a decision by the PI before the repository is made public; both are also in the history.

1. **E-mail addresses of third parties**: 37 addresses of authors and data submitters, in 17 tracked files under `meta/` (full texts of articles, PRIDE project records, one GEO record). Several are personal addresses (gmail, hotmail).
2. **Third-party files whose redistribution could not be judged, or is restricted**: the supplementary PDF and six Excel tables of Quirós et al. 2017 (no licence in the files), one PubMed Central record of a 2005 PNAS article (abstract, © National Academy of Sciences), two articles under non-commercial licences (one of them CC BY-NC-ND, kept together with a converted text version), the MSigDB Hallmark gene-set file, and a file listing of another group's GitHub repository.

No token, password, API key or `.env`-type file was found in the tracked files or in the history. The only e-mail addresses in commit metadata are the PI's institutional address (author and committer of all 28 commits) and `noreply@anthropic.com` (co-author lines).

Sections 4 and 5 of the instruction (licence files, citation file, `instructions/`, commit) were therefore not carried out.

## 1. Secrets

Method: patterns for GitHub, Anthropic, AWS and Slack tokens, private-key headers, `api_key=`, `NCBI_API_KEY`, `Authorization:` headers, URLs with embedded credentials, and the words password / api key / access token / client secret; file names like `.env`, `*.pem`, `*.key`, `id_rsa`, `.netrc`, `credentials`, `.claude`, `settings.local`. Applied to the tracked files (`git grep`) and to the full history (`git log --all -p`, 205 MB of patch text).

| Item | Tracked files | History |
|---|---|---|
| Tokens, keys, passwords | none | none |
| `.env`-type or credential files | none | none |
| `email=` / `api_key=` / `tool=` in request URLs | none | none |
| E-mail addresses in commit metadata | - | PI's institutional address (28 commits); `noreply@anthropic.com` in co-author lines |
| E-mail addresses in file contents | 38 distinct: 37 of third parties (below) and one service address of the EBI file server (`prd_ascp@fasp.ebi.ac.uk`, 59 occurrences in PRIDE file lists) | the same set; no address that is absent from the current tree, apart from the two of the commit metadata |

Files with third-party e-mail addresses (number of distinct addresses):

| File | Addresses | What the file is |
|---|---|---|
| `meta/kalko2014/PMC3937154.xml` | 25 | Full text of Kalko et al. 2014 (author list) |
| `meta/agent_v6_proteome/epmc_PMC10331581_fulltext.xml`, `.txt` | 2 | Full text of the EMBO Mol Med 2023 article |
| `meta/agent_A2/raw/PMC9458463.xml`, `.txt` | 2 | Full text (Nucleic Acids Research 2022); one is the publisher's permissions address |
| `meta/agent_A2/raw/PMC9170171.xml`, `.txt` | 1 | Full text (PNAS 2022) |
| `meta/agent_A2/raw/PMC13072105.xml`, `.txt` | 1 | Full text (Cells 2026) |
| `meta/prjeb73353/PMC1308896.efetch.xml` | 1 | PubMed Central record (PNAS 2005) |
| `meta/agent_v6_proteome/pride_PXD020181_project.json`, `pride_PXD033029_project.json`, `pride_PXD039029_project.json` | 2, 1, 1 | PRIDE project records (submitter and lab head) |
| `meta/agent_v6_proteome/pride_PXD020181_files_v3.json`, `pride_PXD033029_files_v3.json`, `pride_PXD039029_files_v3.json` | 1 each | PRIDE file lists (only the EBI service address) |
| `meta/agent_v6_proteome/geo_GSE199201_brief.txt` | 1 | GEO series record (contact) |

All of these addresses are already public in the sources named; they are listed because the instruction names personal e-mail addresses as a stop condition. The addresses themselves are not repeated here.

## 2. Local paths

24 tracked text files contain `/Users/lab-ani/` (and one tracked binary, `env/stan_test`, a compiled test program for arm64 macOS). No other home-directory path was found.

| File | Lines | Kind |
|---|---|---|
| `sim/results/loo_bayes.log` | 338 | log (frozen) |
| `analysis/posthoc/01_rerun_v7.log`, `01_rerun_v10.log`, `01_rerun_one.log` | 168 each | logs (post hoc) |
| `sim/results/loo_final_v7.log` | 156 | log (frozen) |
| `sim/results/one_v9.log`, `loo_v10.log`, `loo_intervals.log`, `loo_groups.log` | 144 each | logs (frozen) |
| `sim/results/loo_scaled.log` | 138 | log (frozen) |
| `sim/results/loo_human.log` | 108 | log (frozen) |
| `sim/results_v2/laplace_vs_nuts.err` | 66 | log (frozen) |
| `analysis/p4/dry_run.out` | 36 | log (frozen) |
| `pipeline/ref/gencode_M39/index.log` | 13 | log |
| `analysis/exploratory/explore.out` | 10 | log |
| `sim/results/loo_intervals_summary.txt` | 4 | summary (frozen) |
| `env/stan_install.log` | 4 | install log |
| `env/fastp.install.log` | 3 | install log |
| `env/sratools.packages.txt`, `salmon.packages.txt`, `fastp.packages.txt` | 1 each | package lists |
| `pipeline/logs/00_reference.log` | 1 | log |
| `analysis/p4/fetch_heldout.log` | 1 | log (frozen) |
| **`pipeline/config.sh`** | 1 | **code**: `ROOT=/Users/lab-ani/mito_fidelity` (line 2). Anyone re-running the pipeline has to change this line |

## 3. Third-party files

Licences are given as stated inside the file, or as "not stated in the file" when the file carries none. Where a licence is known only from general knowledge of the source and was not confirmed from the file or the site during this check, it is marked "to be confirmed".

### 3a. Files that need a decision

| Files | Size | Source | Licence | Note |
|---|---|---|---|---|
| `meta/gene_sets/quiros2017/JCB_201702058_sm.pdf`; `JCB_201702058_TablesS3-S8/*.xlsx` (6 files) | 7.1 MB | Supplementary material of Quirós et al. 2017, J Cell Biol (Rockefeller University Press) | **not stated in the files; unknown** | The largest third-party item. The lists used in the analysis are derived from Table S5 (`meta/gene_sets/quiros2017/TableS5_common_changes.tsv`, `prereg/gene_sets/ISRmt_candidates.tsv`) |
| `meta/prjeb73353/PMC1308896.efetch.xml` | 9 kB | PubMed Central record of Tyynismaa et al. 2005, PNAS (metadata and abstract; no body text) | "Copyright © 2005, The National Academy of Sciences"; no open licence in the file | `PMC1308896.xml` beside it is only a server error message (150 bytes) |
| `meta/agent_A2/raw/PMC9170171.xml`, `.txt` | 261 kB | Full text, PNAS 2022 (Europe PMC) | **CC BY-NC-ND 4.0** (in the file) | The `.txt` is a converted copy; "no derivatives" may not allow distributing it |
| `meta/agent_A2/raw/PMC9458463.xml`, `.txt` | 221 kB | Full text, Nucleic Acids Research 2022 | **CC BY-NC 4.0** (in the file) | Non-commercial; not compatible with releasing the documents of this repository as a whole under CC BY 4.0 |
| `meta/gene_sets/modules/mh.all.v2026.1.Mm.symbols.gmt` | 48 kB | MSigDB mouse Hallmark collection 2026.1.Mm (Broad Institute) | not stated in the file; MSigDB licence terms, to be confirmed | Used for four gene sets of the secondary analysis |
| `meta/files/github_Myopathy_spectrum_tree.json` | 41 kB | File listing (GitHub API) of another group's repository | unknown | A listing of file names, no file contents |

### 3b. Full texts under licences that allow redistribution with attribution

| Files | Source | Licence (in the file) |
|---|---|---|
| `meta/kalko2014/PMC3937154.xml` | Kalko et al. 2014, BMC Genomics | CC BY 2.0 |
| `meta/agent_v6_proteome/epmc_PMC10331581_fulltext.xml`, `.txt` | EMBO Molecular Medicine 2023 | CC BY 4.0 |
| `meta/agent_A2/raw/PMC13072105.xml`, `.txt` | Cells 2026 (MDPI) | CC BY 4.0 |
| `meta/agent_A2/raw/PMC13493467.xml`, `.txt` | Metabolomics 2026 | CC BY 4.0 |
| `meta/agent_A2/raw/PMC5511143.xml`, `.txt` | Scientific Reports 2017 | CC BY 4.0 |

These contain the author e-mail addresses of section 1.

### 3c. Records and tables from public databases

| Files | Source | Licence |
|---|---|---|
| `meta/parsed/` (152), `meta/esearch/` (33), `meta/agent_v6_data/` (5), `meta/files/geo_file_listing.tsv`, `GSE184951.filelist.txt`, `GSE224780.filelist.txt`, `GSE129811_Readme_PatientControlMatching.txt`, `sim/variance_sources/` (2), `analysis/posthoc/06_refetch/` | NCBI GEO: series and sample records, search results, file listings, one supplementary readme | NCBI places no restriction on use of the records; text written by submitters remains theirs. No licence statement in the files |
| `meta/sra/` (12), `analysis/posthoc/06_refetch/*.runinfo.csv`, `*.biosample.xml` | NCBI SRA run tables and BioSample records | as above |
| `meta/ena/` (4), `meta/agent_A2/raw/ena_*` | European Nucleotide Archive run tables | EMBL-EBI terms of use; no licence statement in the files |
| `meta/files/GSA_CRA022003_summary.txt` | Genome Sequence Archive (CNCB) record | unknown |
| `meta/agent_A2/raw/bs_*.json` (20), `epmc_*.json` (5), `meta/agent_v6_proteome/epmc_*.json` (2) | BioStudies / ArrayExpress and Europe PMC search results | EMBL-EBI terms of use; Europe PMC results contain abstracts of the articles found, whose licences differ by article |
| `meta/agent_v6_proteome/pride_*.json` (8) | PRIDE project records and file lists | EMBL-EBI terms of use; to be confirmed |
| `meta/orthologs/mouse_human_homologies_e116.tsv` (2.4 MB) | Ensembl Compara release 116, rows with a human partner | Ensembl data are provided without restriction on use; to be confirmed |
| `meta/gene_sets/modules/ReactomePathways.gmt.zip`, `meta/gene_sets/reactome_R-HSA-380994.json`, `reactome_R-HSA-381042.json` | Reactome release 98 | Reactome licence (CC0 according to Reactome; to be confirmed) |
| `analysis/posthoc/08_reads/chr1_20740001_20760000.fa` | 20 kb of the mouse reference genome GRCm39 | no restriction known |

### 3d. Files of this project that are derived from third-party material

| Files | Derived from |
|---|---|
| `prereg/positive_control/lin2024_dele1_dependent.tsv` | Gene lists of Lin et al. 2024 (EMBO J), supplementary datasets |
| `prereg/gene_sets/ISRmt_candidates.tsv`, `meta/gene_sets/quiros2017/TableS5_common_changes.tsv` | Table S5 of Quirós et al. 2017 |
| `analysis/genes/modules.tsv` | Mouse MitoCarta3.0 (Broad Institute; the original `.xls` is not tracked), Reactome, MSigDB Hallmark, Quirós 2017, Lin 2024 |
| `analysis/effects/GSE273310_EV7counts/` | Effects computed from the authors' count table (Dataset EV7 of Lin et al. 2024); the count table itself is not tracked |
| `analysis/posthoc/08_reads/mir133b_floxed_pm60.fa` | 251-nt sequence printed in Heyer et al. 2012 (J Neurosci), with flanks from GRCm39 |
| `ledger/AUDIT*.md`, `ledger/additions_v6.md`, `ledger/tiers_proposal.md`, `meta/agent_A2/REPORT.md`, `meta/agent_A2/mtdna_mouse_datasets.tsv`, `meta/agent_A3/*`, `meta/agent_v6_proteome/proteome_sources.tsv` | Notes and tables written in this project from GEO records and the cited papers (own wording, with accession numbers and PubMed identifiers); no file from a third party |
| `manuscript/METHODS_draft.md` | Cites values of Table 9 of Kalko et al. 2014 (CC BY 2.0) |

Not tracked (see `.gitignore`): FASTQ and SRA files, quantification output, the HGNC table, the MitoCarta3.0 workbook, the MGI marker list, the unpacked Reactome gene sets, the held-out series matrices and authors' count tables.

## 4. Files that are only in the history

47 paths are in the history and not in the current tree. All are earlier names of figures and tables of this project (renamed in instruction v15): 21 PNG, 12 PDF and 12 TIFF under `figures/out/` and `figures/cvd/`, and `tables/TableS2_sensitivity_all.tsv`, `tables/TableS3_gene_sets.tsv`. No third-party file and no data file was ever removed from the tree. Largest 30:

| Bytes | Path |
|---|---|
| 1,154,620 | `figures/cvd/FigureS6_indicator_genes_all_cvd.png` |
| 1,138,368 | `figures/out/FigureS6_indicator_genes_all.tiff` |
| 1,098,666 | `figures/out/FigureS9_direct_similarity.tiff` |
| 1,091,470 | `figures/cvd/FigureS5_gene_sets_all_cvd.png` |
| 868,798 | `figures/out/FigureS5_gene_sets_all.tiff` |
| 868,245 | `figures/cvd/FigureS4_sensitivity_all_cvd.png` |
| 803,596 | `figures/out/FigureS4_sensitivity_all.tiff` |
| 598,196 | `figures/cvd/Figure2_simulations_cvd.png` |
| 586,340 | `figures/out/Figure2_simulations.tiff` |
| 585,804 | `figures/out/FigureS8_readings_by_truth.tiff` |
| 572,162 | `figures/out/Figure4_predictions_sensitivity.tiff` |
| 558,451 | `figures/cvd/Figure4_predictions_sensitivity_cvd.png` |
| 529,136 | `figures/cvd/Figure3_mouse_component_cvd.png` |
| 522,754 | `figures/out/Figure3_mouse_component.tiff` |
| 466,190 | `figures/out/FigureS6_indicator_genes_all.png` |
| 462,655 | `figures/out/FigureS4_sensitivity_all.png` |
| 453,957 | `figures/out/FigureS5_gene_sets_all.png` |
| 415,328 | `figures/out/FigureS9_direct_similarity.png` |
| 393,928 | `figures/out/Figure2_simulations.png` |
| 381,273 | `figures/out/Figure3_mouse_component.png` |
| 362,629 | `figures/out/Figure4_predictions_sensitivity.png` |
| 268,051 | `figures/cvd/FigureS3_GSE43698_sex_cvd.png` |
| 229,427 | `figures/out/FigureS8_readings_by_truth.png` |
| 182,654 | `figures/out/FigureS10_GSE156267_labels.tiff` |
| 167,468 | `figures/out/FigureS3_GSE43698_sex.tiff` |
| 149,564 | `figures/out/FigureS1_patient_level.tiff` |
| 143,695 | `figures/cvd/FigureS1_patient_level_cvd.png` |
| 132,975 | `figures/out/FigureS3_GSE43698_sex.png` |
| 114,024 | `figures/out/FigureS2_mdx_reads.tiff` |
| 112,150 | `figures/out/FigureS10_GSE156267_labels.png` |

Because the third-party files of section 3 have been tracked since the first commit (`05d94b3`, which carries the tag `prereg-v1.0`), removing them from the current tree would leave them in the history.

## 5. Large files

Tracked files of 5 MB or more: three. None exceeds 50 MB. 92 further files are between 1 and 5 MB.

| Bytes | File |
|---|---|
| 17,800,183 | `analysis/posthoc/01_replicates_v7.tsv.gz` |
| 17,782,447 | `analysis/posthoc/01_replicates_one.tsv.gz` |
| 9,738,588 | `analysis/genes/universe.tsv` |

## 6. Tags

All nine tags are on the remote and point to the same objects as the local tags (for annotated tags, tag object and tagged commit both compared).

| Tag | Tag object or commit | Tagged commit | Remote |
|---|---|---|---|
| `prereg-v1.0` | `8baab67` | `05d94b3` | same |
| `prereg-v1.1` | `024bebc` | `e052cbb` | same |
| `phase3-prereg-v1.1` | `4a028e1` | `ab7ce33` | same |
| `prereg-v1.2` | `9b96a5e` (lightweight) | `9b96a5e` | same |
| `prereg-v1.2-clarified` | `b020df6` | `8f1e95f` | same |
| `prereg-v1.2-clarified-2` | `f49b78d` | `f251d27` | same |
| `phase4-results-v1.2` | `4d6a633` | `914b19e` | same |
| `posthoc-plan-v1` | `5ed4795` (lightweight) | `5ed4795` | same |
| `posthoc-plan-v1.1` | `f4be6b7` (lightweight) | `f4be6b7` | same |

## Follow-up (instruction v17, 2026-12-09)

After this check the PI decided not to make full texts and supplementary files of articles public. 27 files were removed from the tree (and, in the public copy, from the whole history); the list, the sources, the licences, the result of the check of the MSigDB licence (CC BY 4.0; the file is kept) and the files that are kept are in `meta/THIRD_PARTY_SOURCES.md`. The licence files, the citation file and `instructions/README.md` were added in the same commit. The tables above describe the state before the removal.
