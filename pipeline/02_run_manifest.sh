#!/bin/bash
# マニフェスト（1 列目 dataset、2 列目 run。# で始まる行は飛ばす）の全ランを、同時に J 本ずつ処理する。
# 使い方: pipeline/02_run_manifest.sh pipeline/manifests/X.tsv [同時実行数 J] [1 本あたりのスレッド数] [fetch|quant]
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); MAN=$1; J=${2:-3}; T=${3:-6}; MODE=${4:-quant}; LOG=$HERE/logs/$(basename "$MAN" .tsv).$MODE.log
if [ "$MODE" = fetch ]; then grep -v '^#' "$MAN" | cut -f1,2 | tr '\t' '\n' | xargs -n 2 -P "$J" "$HERE/01a_fetch_sra.sh" >> "$LOG" 2>&1
else grep -v '^#' "$MAN" | awk -F'\t' -v t="$T" '{print $1; print $2; print t}' | xargs -n 3 -P "$J" "$HERE/01_quant_run.sh" >> "$LOG" 2>&1; fi
echo "manifest $MODE finished: ok=$(grep -c -E ' (done|sra ok|sra present|already quantified)' "$LOG") errors=$(grep -c -i -E 'failed|error' "$LOG")" >> "$LOG"; tail -1 "$LOG"
