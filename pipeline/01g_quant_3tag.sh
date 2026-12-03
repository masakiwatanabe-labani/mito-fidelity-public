#!/bin/bash
# 3' 端のタグ型ライブラリ（PRJEB73353）。cDNA 側（長いほうのリード）だけを片側リードとして使う。
# fastp でアダプターとポリ A／ポリ X を切り、salmon は長さの補正なし（--noLengthCorrection）、GC・配列の偏りの補正なし。
# 21 塩基側（共通 12 塩基＋9 塩基）は使わない。9 塩基が UMI かどうか確かめていないので、重複の除去はしていない。
# 使い方: pipeline/01g_quant_3tag.sh <dataset> <run> [threads]
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; T=${3:-6}; FASTP=$ROOT/env/fastp/bin/fastp
FQ=$ROOT/pipeline/fastq/$DS/$RUN; OUT=$ROOT/pipeline/quant/$DS/$RUN; mkdir -p "$FQ" "$OUT"
[ -s "$OUT/quant.sf" ] && { echo "$RUN already quantified"; exit 0; }
"$SRATOOLS/fasterq-dump" --split-files -e "$T" -O "$FQ" -t "$FQ/tmp" "$ROOT/pipeline/sra/$DS/$RUN.sra" > "$OUT/fasterq-dump.log" 2>&1
l1=$(sed -n 2p "$FQ/${RUN}_1.fastq" | wc -c); l2=$(sed -n 2p "$FQ/${RUN}_2.fastq" | wc -c); if [ "$l1" -gt "$l2" ]; then C=1; else C=2; fi; echo "cdna_mate=$C len=$((l1-1))/$((l2-1))" > "$OUT/cdna_mate.txt"
"$FASTP" -i "$FQ/${RUN}_$C.fastq" -o "$FQ/t.fastq" --trim_poly_x --poly_x_min_len 10 --disable_quality_filtering -l 31 -w "$T" -j "$OUT/fastp.json" -h "$OUT/fastp.html" > "$OUT/fastp.log" 2>&1
"$SALMON" quant -i "$INDEX" -l A --validateMappings --noLengthCorrection -r "$FQ/t.fastq" -p "$T" -o "$OUT" > "$OUT/salmon.stdout.log" 2>&1
[ -s "$OUT/quant.sf" ] || { echo "salmon failed: $RUN" >&2; exit 1; }
rm -rf "$FQ"; echo "$RUN done"
