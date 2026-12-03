#!/bin/bash
# 3' 端のライブラリの片側リード（GSE224780、Lexogen QuantSeq FWD と台帳に記録）。01g（PRJEB73353）と同じ考え方で、入力が片側 1 本のもの。
# fastp でアダプターとポリ A／ポリ X を切り、先頭 12 塩基（ランダムプライマー由来の部分。Lexogen の推奨の前処理に合わせた）を落とす。
# salmon は長さの補正なし（--noLengthCorrection）、GC・配列の偏りの補正なし。向きは -l A で自動判定（結果は lib_format_counts.json）。
# 使い方: pipeline/01h_quant_3tag_single.sh <dataset> <run> [threads]
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; T=${3:-4}; FASTP=$ROOT/env/fastp/bin/fastp
FQ=$ROOT/pipeline/fastq/$DS/$RUN; OUT=$ROOT/pipeline/quant/$DS/$RUN; mkdir -p "$FQ" "$OUT"
[ -s "$OUT/quant.sf" ] && { echo "$RUN already quantified"; exit 0; }
"$(dirname "$0")/01a_fetch_sra.sh" "$DS" "$RUN"
"$SRATOOLS/fasterq-dump" --split-3 --skip-technical -e "$T" -O "$FQ" -t "$FQ/tmp" "$ROOT/pipeline/sra/$DS/$RUN.sra" > "$OUT/fasterq-dump.log" 2>&1
"$FASTP" -i "$FQ/$RUN.fastq" -o "$FQ/t.fastq" --trim_front1 12 --trim_poly_x --poly_x_min_len 10 --disable_quality_filtering -l 31 -w "$T" -j "$OUT/fastp.json" -h "$OUT/fastp.html" > "$OUT/fastp.log" 2>&1
"$SALMON" quant -i "$INDEX" -l A --validateMappings --noLengthCorrection -r "$FQ/t.fastq" -p "$T" -o "$OUT" > "$OUT/salmon.stdout.log" 2>&1
[ -s "$OUT/quant.sf" ] || { echo "salmon failed: $RUN" >&2; exit 1; }
rm -rf "$FQ"; echo "$RUN done"
