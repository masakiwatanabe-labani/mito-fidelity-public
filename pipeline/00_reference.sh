#!/bin/bash
# 参照の取得と salmon の索引づくり（ゲノム全体をデコイにする）。使い方: pipeline/00_reference.sh [threads]
set -euo pipefail
source "$(dirname "$0")/config.sh"; T=${1:-12}; mkdir -p "$REF"; cd "$REF"
for f in gencode.v${GENCODE_RELEASE}.transcripts.fa.gz GRCm39.primary_assembly.genome.fa.gz gencode.v${GENCODE_RELEASE}.primary_assembly.basic.annotation.gtf.gz MD5SUMS; do
  [ -s "$f" ] || curl -sS -L --retry 5 -o "$f" "$GENCODE_BASE/$f"
done
for f in gencode.v${GENCODE_RELEASE}.transcripts.fa.gz GRCm39.primary_assembly.genome.fa.gz gencode.v${GENCODE_RELEASE}.primary_assembly.basic.annotation.gtf.gz; do
  want=$(grep " $f\$" MD5SUMS | cut -d' ' -f1); got=$(md5 -q "$f"); [ "$want" = "$got" ] || { echo "MD5 mismatch: $f" >&2; exit 1; }
done
# デコイ名（ゲノムの配列名）と、転写産物＋ゲノムの結合 FASTA
gzip -dc GRCm39.primary_assembly.genome.fa.gz | grep '^>' | cut -d' ' -f1 | sed 's/^>//' > decoys.txt
cat gencode.v${GENCODE_RELEASE}.transcripts.fa.gz GRCm39.primary_assembly.genome.fa.gz > gentrome.fa.gz
# 転写産物 → 遺伝子の対応表（FASTA の見出しから）
gzip -dc gencode.v${GENCODE_RELEASE}.transcripts.fa.gz | grep '^>' | sed 's/^>//' | awk -F'|' 'BEGIN{OFS="\t"}{print $1,$2,$6,$8}' > tx2gene.tsv
"$SALMON" index -t gentrome.fa.gz -d decoys.txt -i "$INDEX" -k $KMER --gencode -p $T > index.log 2>&1
"$SALMON" --version > salmon.version.txt 2>&1; echo "reference OK: $INDEX"
