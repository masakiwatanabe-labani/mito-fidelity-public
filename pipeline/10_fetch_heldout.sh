#!/bin/bash
# Phase 4: 取り置きデータの取得。**PI の指示があるまで実行しない。** 取得先は analysis/p4/heldout/（git には入れない）。md5 を pipeline/checksums/heldout_md5.txt に記録する。
# ヒトのアレイは GEO の処理済みの値（series matrix）、ヒトの RNA-seq は著者のカウント表、GSE132234 は主の 12 本（24 ラン）を FASTQ から統一パイプラインで定量する。
set -uo pipefail; cd "$(dirname "$0")/.."; D=analysis/p4/heldout; mkdir -p $D; G=https://ftp.ncbi.nlm.nih.gov/geo/series
get() { [ -s "$D/$(basename "$1")" ] || curl -sS -f -m 1800 -o "$D/$(basename "$1")" "$1" || echo "FAILED $1"; }
for x in GSE43nnn/GSE43698 GSE18nnn/GSE18715 GSE6nnn/GSE6011 GSE38nnn/GSE38417 GSE109nnn/GSE109178 GSE1nnn/GSE1462 GSE42nnn/GSE42986; do get $G/$x/matrix/$(basename $x)_series_matrix.txt.gz; done
get $G/GSE129nnn/GSE129811/suppl/GSE129811_AWVM29samples.HTSeq.counts.tsv.gz
get $G/GSE115nnn/GSE115650/suppl/GSE115650_biopsy_genecounts.csv.gz
get $G/GSE184nnn/GSE184951/suppl/GSE184951_RAW.tar
get $G/GSE201nnn/GSE201255/suppl/GSE201255_raw_counts.txt.gz; get $G/GSE201nnn/GSE201255/suppl/GSE201255_sample_order.txt.gz
get $G/GSE202nnn/GSE202745/suppl/GSE202745_exp3105-x2-switched-RawCountsTable.txt.gz
get $G/GSE132nnn/GSE132234/suppl/GSE132234_mick_counts.txt.gz
( cd $D && md5 -r * ) > pipeline/checksums/heldout_md5.txt
# GSE132234 の主の 12 本（24 ラン、約 4 GB）: 取得 → 定量 → 遺伝子単位の表
pipeline/02_run_manifest.sh pipeline/manifests/GSE132234_main12.tsv 3 4 fetch
pipeline/02_run_manifest.sh pipeline/manifests/GSE132234_main12.tsv 2 6 quant
env/venv/bin/python pipeline/03b_gene_level.py pipeline/manifests/GSE132234_main12.tsv
