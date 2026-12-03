# 機能モジュールと記号の対応表の取得元（2026-12-04 取得）

- `hgnc_complete_set.txt`：https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt（ヒトの Ensembl の遺伝子 ID と記号の対応）
- `Mouse.MitoCarta3.0.xls`：https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Mouse.MitoCarta3.0.xls（シート「C MitoPathways」）
- `ReactomePathways.gmt.zip`：https://reactome.org/download/current/ReactomePathways.gmt.zip（Reactome 第 98 版）
- `mh.all.v2026.1.Mm.symbols.gmt`：https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Mm/（MSigDB マウスの Hallmark、2026.1.Mm）
- オルソログ：`meta/orthologs/`。Ensembl 116 の Compara（https://ftp.ensembl.org/pub/release-116/tsv/ensembl-compara/homologies/mus_musculus/Compara.116.protein_default.homologies.tsv.gz、CHECKSUMS と一致）から、相手がヒトの行を抜いたもの。BioMart は 502 で使えなかった。
- md5 は `SOURCES.md5`。大きいファイル（HGNC、MitoCarta、展開した gmt）は git に入れていない。
- `MRK_List2.rpt`：https://www.informatics.jax.org/downloads/reports/MRK_List2.rpt（MGI。マウスの現行記号と旧記号・別名。2026-12-04 取得。git には入れていない）
