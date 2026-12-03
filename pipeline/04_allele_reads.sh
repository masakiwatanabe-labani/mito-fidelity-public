#!/bin/bash
# 1 ランの .sra から、Chchd10 G54（ヒト G58 に当たる）と Dele1 エクソン 2 のガイド部位をまたぐリードだけを抜き出す。
# 使い方: pipeline/04_allele_reads.sh <dataset> <run> [threads]。アンカーは pipeline/allele/anchors.tsv。数えるのは 05_allele_count.py
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; T=${3:-3}; O=$ROOT/pipeline/allele/$DS/$RUN.hits.txt
[ -s "$O.done" ] && { echo "$RUN present"; exit 0; }
TMP=$ROOT/pipeline/allele/$DS/tmp_$RUN; mkdir -p "$TMP"
"$SRATOOLS/fasterq-dump" --split-spot --skip-technical --stdout -e "$T" -t "$TMP" "$ROOT/pipeline/sra/$DS/$RUN.sra" 2> "$O.log" | python3 -I "$ROOT/pipeline/04b_filter.py" "$ROOT/pipeline/allele/anchors.grep" > "$O" || true
rm -rf "$TMP"; wc -l < "$O" > "$O.done"; echo "$RUN allele done $(cat "$O.done")"
