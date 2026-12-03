#!/bin/bash
# GSA の fastq.gz が 2 本とも md5 一致（.ok）になったランから順に定量する。使い方: pipeline/01e_quant_gsa_when_ready.sh <manifest> [threads] [max_wait_min]
set -uo pipefail
cd "$(dirname "$0")/.."; M=$1; T=${2:-4}; MAXW=${3:-600}; t0=$(date +%s); err=0
while :; do
  left=0
  while IFS=$'\t' read -r ds run rest; do
    case "$ds" in \#*) continue;; esac
    [ -s pipeline/quant/$ds/$run/quant.sf ] && continue
    d=pipeline/gsa/$ds
    if [ -e $d/${run}_r1.fastq.gz.ok ] && [ -e $d/${run}_r2.fastq.gz.ok ]; then
      pipeline/01d_quant_fastq.sh $ds $run $d/${run}_r1.fastq.gz $d/${run}_r2.fastq.gz $T || err=$((err+1))
    else left=$((left+1)); fi
  done < "$M"
  [ $left -eq 0 ] && break
  [ $(( ($(date +%s)-t0)/60 )) -ge $MAXW ] && { echo "timeout: $left runs not ready"; break; }
  sleep 120
done
echo "gsa quant finished: errors=$err not_ready=$left"
