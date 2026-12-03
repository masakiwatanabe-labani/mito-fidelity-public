#!/bin/bash
# .sra の途中から 20 万スポットを取り出す（元のリード名つき）。使い方: pipeline/06_subsample_headers.sh <dataset> <run> <outdir>
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; OUT=$3
[ -s "$OUT/${RUN}_1.fastq" ] && exit 0
"$SRATOOLS/fastq-dump" -N 2000001 -X 2200000 --split-files --defline-seq '@$sn/$ri bc=$sg' --defline-qual '+' -O "$OUT" "$ROOT/pipeline/sra/$DS/$RUN.sra" > "$OUT/$RUN.log" 2>&1
