# mito-fidelity

A staged, preregistered re-analysis of public transcriptome data asking whether the transcriptional response shared by mouse models of primary mitochondrial disease in skeletal muscle is reproduced in patients.

Documents written up to 2026-12-04 are in Japanese; documents written afterwards are in English. The preregistration and its change log have English translations (`prereg/PREREGISTRATION.en.md`, `prereg/CHANGELOG.en.md`); **the Japanese originals are authoritative**.

## Research questions

1. **(a) Is there a common component?** Do four groups of mouse mitochondrial-disease models (Chchd10, Cox10, Twinkle, Polg) share a component of gene-expression change that is recovered when each group is left out in turn?
2. **(b) Is it conserved in humans?** Does the component, estimated in mouse only, appear in muscle from patients with mitochondrial myopathy?
3. **(c) Is it specific?** Is it specific to primary mitochondrial dysfunction, or shared with diseases whose primary cause is not mitochondrial (muscular dystrophies and others)?

Design in one paragraph: each dataset is reduced to one vector of per-gene effects (log2 difference, disease vs control). The **common component** ĉ is the mean of the four mouse mitochondrial group effects; a **non-specific injury component** n̂ is the mean of three non-primary mouse models (mdx, denervation, C26 cachexia). A target dataset's effect is regressed on (ĉ, n̂) with an errors-in-variables correction; the coefficient on ĉ is on a scale where the average mouse mitochondrial model equals 1. Human cohorts, a myotube inhibitor experiment (positive control) and an exercise-training experiment (negative control) were held out and opened once (Phase 4). Decision rules were fixed before opening.

## Status and headline results

Phase 4 was run on 2026-12-04 (`analysis/RESULTS_phase4.md`, tag `phase4-results-v1.2`).

| Prediction | Coefficient [interval] | Outcome |
|---|---|---|
| 1 Mouse leave-one-out (post hoc after a label correction) | 4 of 4 groups positive | not counted as confirmatory |
| 2 Conservation in three human mitochondrial cohorts | −0.25 [−0.44, −0.04] | no effect of meaningful size |
| 3 Specificity: mito vs dystrophy within GSE43698 | 0.35 [0.12, 0.58] | supported (sensitive to the sex covariate) |
| 5 Positive control: injury component in human DMD | 0.61 [0.37, 0.85] | met |
| 6 Positive control: mitochondrial inhibitors in myotubes | 0.58 [0.35, 0.84] | met |
| 7 Negative control: exercise training | 0.49 [0.22, 0.76] | **not met** |

Exploratory analyses added after the decisions are kept apart in `analysis/exploratory/` (`RESULTS_exploratory.md`).

## Directory layout

| Path | Contents |
|---|---|
| `prereg/` | Preregistration (`PREREGISTRATION.md`, current text; older versions `PREREGISTRATION.v*.md`), change log, the unadopted v2.0 draft, English translations |
| `ledger/` | Dataset and sample ledgers built from GEO metadata and the original papers (`datasets.tsv`, `samples.tsv`) and audit notes |
| `meta/` | Parsed GEO metadata, gene sets, orthologue table, literature extracts. Large third-party files are not tracked (see `.gitignore`) |
| `scripts/` | Scripts that built the ledger (system Python, standard library only) |
| `pipeline/` | Uniform RNA-seq processing (salmon 2.12.0, GENCODE M39): fetch, quantification, gene-level tables, read-level checks of labels (`qc/`), manifests, checksums. FASTQ and quantification output are not tracked |
| `sim/` | Simulations used to choose and check the interval and decision rules (`DESIGN.md`, `RESULTS_v*.md`) |
| `analysis/` | Phase 3 (mouse): `01_design.py` … `07_bayes.py`, `lib_components.py`, `effects/`, `results/`, `RESULTS_phase3_v1.1.md` |
| `analysis/v2/` | Post hoc mouse analyses after Phase 3 (GSE156267 regrouping, one-component design) |
| `analysis/p4/` | Phase 4 (held-out data): `01_target_effects.R`, `02_phase4.py`, `inputs_real.R`, `targets_*.yaml`; `dry/` = end-to-end rehearsal on stand-in data, `real/` = the actual run (`qc/`, `effects/`, `results/`) |
| `analysis/exploratory/` | Exploratory analyses added after the Phase 4 decisions |
| `figures/` | Figure and table generators (`make_figures.py` with `make_figures_b.py` for Figs 1-6, `make_supp.py` for Supplementary Figs 1-7, `make_tables.py`; shared code in `common.py`), output in `figures/out/` (PDF, 300 dpi PNG and TIFF; the first version of the figures is kept in `figures/out_v1/`), the colour-vision simulation (`cvd_sim.py`, output in `figures/cvd/`), and the record of source files and commits (`SOURCES_figures.md`, `SOURCES_supplementary_figures.md`, `SOURCES_tables.md`) |
| `tables/` | Tables 1–2 and supplementary tables (`TABLES.md`, `*.tsv`); `dataset_roles.tsv` holds the hand-written role descriptions |
| `manuscript/` | Drafts of the Methods section and the figure legends |
| `env/` | Software versions (`README.md`, lock files, install logs). The environments themselves are not tracked |

## Tags

| Tag | Commit | Meaning |
|---|---|---|
| `prereg-v1.0` | `05d94b3` | Preregistration v1.0, committed before any estimation |
| `prereg-v1.1` | `e052cbb` | v1.1: corrections made before Phase 3 (Twinkle group, gene sets, indicator-gene list) |
| `phase3-prereg-v1.1` | `ab7ce33` | Frozen Phase 3 results under v1.1. Prediction 1 not met (undecidable) under the registered rule |
| `prereg-v1.2` | `9b96a5e` | v1.2: GSE156267 group assignment corrected from reads; prediction 1 becomes post hoc. Made after seeing mouse results, before opening held-out data |
| `prereg-v1.2-clarified` | `8f1e95f` | Eight points settled before opening the held-out data (section 18) |
| `prereg-v1.2-clarified-2` | `f251d27` | Handling of sex in GSE43698, settled after quality control and before the decisions were run (section 18.1) |
| `phase4-results-v1.2` | `914b19e` | Frozen Phase 4 results: decisions, secondary and sensitivity analyses |

Everything after `phase4-results-v1.2` is exploratory or documentation.

## Reproducing

The work was done on one Mac (arm64, macOS). Versions are in `env/README.md`.

1. **Environment.** Python 3.9 virtual environment at `env/venv` from `env/requirements.lock.txt`. R 4.6.1 with Bioconductor 3.24 packages in `env/Rlib` (limma 4.0.0, edgeR 5.0.0, affy, annotation packages). salmon 2.12.0, fastp 1.4.0 and sra-tools 3.4.1 in micromamba environments (`env/*.packages.txt`). All commands are run from the repository root.
2. **Reference and quantification.** `pipeline/00_reference.sh` builds the GENCODE M39 salmon index. `pipeline/02_run_manifest.sh <manifest> … fetch|quant` fetches and quantifies the runs listed in `pipeline/manifests/`; `pipeline/03b_gene_level.py <manifest>` makes gene-level tables. Details and the special cases (3′-tag libraries, adapter trimming) are in `pipeline/README.md`.
3. **Phase 3 (mouse).** `analysis/01_design.py` → `02_filter.R` → `03_gene_universe.py` → `04_effects.R` → `05_boot.py` → `06_main.py` (→ `07_bayes.py`). The regrouped mdx contrast used from v1.2 is made by `analysis/v2/01_mdx_regroup.R`.
4. **Phase 4 (held-out data).**
   - `bash pipeline/10_fetch_heldout.sh` downloads the GEO series matrices and author count tables into `analysis/p4/heldout/`, records md5 sums in `pipeline/checksums/heldout_md5.txt`, and quantifies the 12 GSE132234 samples. The platform annotation `meta/platforms/GPL13607.full.txt` and the HGNC table are fetched separately (sources in `env/README.md` and `meta/`).
   - `env/venv/bin/python analysis/p4/00_protein_table.py`
   - `Rscript analysis/p4/01_target_effects.R real` (quality tables and per-contrast effects)
   - `OMP_NUM_THREADS=6 env/venv/bin/python analysis/p4/02_phase4.py real` (decisions, secondary and sensitivity analyses; bootstrap seeds are fixed in `analysis/lib_components.py`)
   - Replace `real` by `dry` to run the rehearsal on stand-in data, which needs no held-out data.
5. **Exploratory.** `Rscript analysis/exploratory/p3_age.R`, then `OMP_NUM_THREADS=6 env/venv/bin/python analysis/exploratory/explore.py`.
6. **Figures and tables.** `env/venv/bin/python figures/make_figures.py`, `env/venv/bin/python figures/make_supp.py`, `env/venv/bin/python figures/make_tables.py` (Tables 1 and 2 also as `.docx`), then `env/venv/bin/python figures/cvd_sim.py` for the colour-vision simulation. All numbers are read from result files; model descriptions, tissues and ages in Table 1 come from `tables/dataset_roles.tsv`.

Not tracked and therefore to be regenerated: FASTQ/SRA files, salmon output, per-sample expression matrices and bootstrap arrays of each contrast (`E.tsv.gz`, `W.tsv.gz`, `boot.npy`), downloaded held-out files, third-party supplementary files.

## Known limitations to keep in mind

- GSE156267 (mdx): the registered genotypes do not match the reads; groups were reassigned from reads after seeing the registered result (`pipeline/qc/LABELS_GSE156267.md`).
- GSE43698: registered sex disagrees with expression in 5 of 29 samples, and the registered age of the mitochondrial patients is age at onset (`pipeline/qc/LABELS_GSE43698.md`).
- The negative control was not met, and the two coefficients of the two-component model are strongly negatively related across datasets (`analysis/exploratory/RESULTS_exploratory.md`). A positive coefficient is not by itself evidence for the common component.
- Simulated coverage of the intervals falls below 0.90 under some conditions (`prereg/PREREGISTRATION.md` section 9.1).
