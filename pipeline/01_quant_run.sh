#!/bin/bash
# 1 ラン: .sra を取得・検証 → fasterq-dump で FASTQ に → salmon で定量。ペア・シングルは出てきたファイルの数で決まる。
# 使い方: pipeline/01_quant_run.sh <dataset> <run> [threads]
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; T=${3:-8}
FQ=$ROOT/pipeline/fastq/$DS/$RUN; OUT=$ROOT/pipeline/quant/$DS/$RUN; mkdir -p "$FQ" "$OUT"
[ -s "$OUT/quant.sf" ] && { echo "$RUN already quantified"; exit 0; }
mkdir "$OUT.lock" 2>/dev/null || { echo "$RUN locked by another job"; exit 0; }; trap 'rmdir "$OUT.lock" 2>/dev/null' EXIT   # 同じランを 2 つのジョブが同時に処理しないため
"$(dirname "$0")/01a_fetch_sra.sh" "$DS" "$RUN"
"$SRATOOLS/fasterq-dump" --split-3 --skip-technical -e "$T" -O "$FQ" -t "$FQ/tmp" "$ROOT/pipeline/sra/$DS/$RUN.sra" > "$OUT/fasterq-dump.log" 2>&1
if [ -s "$FQ/${RUN}_1.fastq" ] && [ -s "$FQ/${RUN}_2.fastq" ]; then IN=(-1 "$FQ/${RUN}_1.fastq" -2 "$FQ/${RUN}_2.fastq"); else IN=(-r "$FQ/$RUN.fastq"); fi
"$SALMON" quant -i "$INDEX" $SALMON_QUANT_OPTS "${IN[@]}" -p "$T" -o "$OUT" > "$OUT/salmon.stdout.log" 2>&1
[ -s "$OUT/quant.sf" ] || { echo "salmon failed: $RUN" >&2; exit 1; }
[ "$KEEP_FASTQ" = 1 ] || rm -rf "$FQ"
echo "$RUN done"
