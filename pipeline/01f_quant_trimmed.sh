#!/bin/bash
# 両端読みのランを、fastp でアダプターを切ってから salmon で定量する（GSE198229 の再定量用）。出力は quant/<dataset>_trimmed/<run>。
# 使い方: pipeline/01f_quant_trimmed.sh <dataset> <run> [threads]
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; T=${3:-6}; FASTP=$ROOT/env/fastp/bin/fastp
FQ=$ROOT/pipeline/fastq/${DS}_trimmed/$RUN; OUT=$ROOT/pipeline/quant/${DS}_trimmed/$RUN; mkdir -p "$FQ" "$OUT"
[ -s "$OUT/quant.sf" ] && { echo "$RUN already quantified"; exit 0; }
"$SRATOOLS/fasterq-dump" --split-3 --skip-technical -e "$T" -O "$FQ" -t "$FQ/tmp" "$ROOT/pipeline/sra/$DS/$RUN.sra" > "$OUT/fasterq-dump.log" 2>&1
# アダプターだけを切る（品質での除去はしない）。重なりからの検出＋TruSeq の配列。31 塩基未満になった組は捨てる（索引の k = 31）
"$FASTP" -i "$FQ/${RUN}_1.fastq" -I "$FQ/${RUN}_2.fastq" -o "$FQ/t_1.fastq" -O "$FQ/t_2.fastq" --detect_adapter_for_pe --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
  --disable_quality_filtering -l 31 -w "$T" -j "$OUT/fastp.json" -h "$OUT/fastp.html" > "$OUT/fastp.log" 2>&1
rm -f "$FQ/${RUN}_1.fastq" "$FQ/${RUN}_2.fastq"
"$SALMON" quant -i "$INDEX" $SALMON_QUANT_OPTS -1 "$FQ/t_1.fastq" -2 "$FQ/t_2.fastq" -p "$T" -o "$OUT" > "$OUT/salmon.stdout.log" 2>&1
[ -s "$OUT/quant.sf" ] || { echo "salmon failed: $RUN" >&2; exit 1; }
rm -rf "$FQ"; echo "$RUN done"
