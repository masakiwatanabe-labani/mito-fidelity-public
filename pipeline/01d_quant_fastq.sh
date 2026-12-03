#!/bin/bash
# すでに手元にある fastq.gz（GSA など）を salmon で定量する。使い方: pipeline/01d_quant_fastq.sh <dataset> <run> <r1.fastq.gz> <r2.fastq.gz|-> [threads]
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; R1=$3; R2=$4; T=${5:-8}; OUT=$ROOT/pipeline/quant/$DS/$RUN; mkdir -p "$OUT"
[ -s "$OUT/quant.sf" ] && { echo "$RUN already quantified"; exit 0; }
if [ "$R2" = "-" ]; then IN=(-r "$R1"); else IN=(-1 "$R1" -2 "$R2"); fi
"$SALMON" quant -i "$INDEX" $SALMON_QUANT_OPTS "${IN[@]}" -p "$T" -o "$OUT" > "$OUT/salmon.stdout.log" 2>&1
[ -s "$OUT/quant.sf" ] || { echo "salmon failed: $RUN" >&2; exit 1; }
echo "$RUN done"
