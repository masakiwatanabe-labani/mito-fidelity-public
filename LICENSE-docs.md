# Licence of the documents, figures and tables

Copyright (c) 2026 Masaki Watanabe and Nobuya Sasaki.

## What is covered by which licence

| Material | Licence |
|---|---|
| Code: all `*.py`, `*.R`, `*.sh` and `*.stan` files, and the contents of `pipeline/` and `scripts/` | MIT License (`LICENSE`) |
| Documents, figures and tables written or made in this project: `prereg/`, `manuscript/`, `figures/out/`, `figures/cvd/`, `tables/`, `ledger/`, every `RESULTS_*.md`, `README.md` and the other Markdown files, and the result files under `analysis/` and `sim/` | Creative Commons Attribution 4.0 International (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/ |
| Third-party material that is kept in this repository: records and tables from public databases (GEO, SRA, ENA, PRIDE, Europe PMC, BioStudies, Ensembl, Reactome), the MSigDB Hallmark gene sets, and the reference sequence segment under `analysis/posthoc/08_reads/` | **Not covered by the licences of this repository.** The terms of each source apply; sources and licences are listed in `meta/THIRD_PARTY_SOURCES.md` |

## CC BY 4.0

You are free to share and adapt the material covered by CC BY 4.0 for any purpose, provided that you give appropriate credit, provide a link to the licence, and indicate if changes were made. The full legal text is at https://creativecommons.org/licenses/by/4.0/legalcode.

Suggested credit: Watanabe M, Sasaki N. Mouse Models of Mitochondrial Myopathy Reproduce the Induction of Key Stress-Response Genes but Show Limited Transcriptome-Wide Concordance with Patient Muscle (analysis repository), 2026. See `CITATION.cff`.

## Notes

- Files of this project that are derived from third-party material (gene lists taken from published supplementary tables, the dataset ledgers, values quoted from published tables) are listed with their sources in section 3 of `meta/THIRD_PARTY_SOURCES.md`. The CC BY 4.0 licence covers the form in which they are presented here; the underlying published data remain subject to the terms of the publications they come from.
- Full texts and supplementary files of articles are not distributed with this repository. `meta/fetch_third_party.sh` retrieves them from their sources.
