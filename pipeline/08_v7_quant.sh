#!/bin/bash
# 第 7 版: GSE224780（筋 12 本、3' 端）と GSE330085（16 本、両端）の取得と定量。シミュレーションと同時に走るのでスレッドは控えめ。
cd "$(dirname "$0")"; L=logs/v7_quant.log
grep -v '^#' manifests/GSE224780.tsv | awk -F'\t' '{print $1; print $2; print 2}' | xargs -n 3 -P 2 ./01h_quant_3tag_single.sh >> $L 2>&1
./02_run_manifest.sh manifests/GSE330085.tsv 3 4 fetch
grep -v '^#' manifests/GSE330085.tsv | awk -F'\t' '{print $1; print $2; print 4}' | xargs -n 3 -P 1 ./01_quant_run.sh >> $L 2>&1
echo "v7 quant finished $(date)" >> $L
