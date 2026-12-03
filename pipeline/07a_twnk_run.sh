#!/bin/bash
# 1 ランを fastq にし、cDNA 側（長いほう）のリードで 07_twnk_reads.py を回す。使い方: pipeline/07a_twnk_run.sh <run>
set -euo pipefail
source "$(dirname "$0")/config.sh"; cd "$ROOT"; RUN=$1; G=pipeline/qc/PRJEB73353_genotype; F=pipeline/sra/PRJEB73353/$RUN.sra
[ -s $G/reads/$RUN.count ] && exit 0
until [ -s "$F.ok" ]; do sleep 30; done
"$SRATOOLS/fasterq-dump" --split-files -e 2 -O $G/fq -t $G/fq "$F" > $G/fq/$RUN.log 2>&1
l1=$(sed -n 2p $G/fq/${RUN}_1.fastq | wc -c); l2=$(sed -n 2p $G/fq/${RUN}_2.fastq | wc -c)
if [ "$l1" -gt "$l2" ]; then C=1; else C=2; fi
python3 -I pipeline/07_twnk_reads.py $RUN $G/fq/${RUN}_$C.fastq > $G/reads/$RUN.count.tmp
echo "$(cat $G/reads/$RUN.count.tmp)	cdna_mate=$C	len=$((l1-1))/$((l2-1))" > $G/reads/$RUN.count; rm -f $G/reads/$RUN.count.tmp
