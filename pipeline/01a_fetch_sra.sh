#!/bin/bash
# 1 ランの .sra を取得し、vdb-validate で整合性を確かめる。使い方: pipeline/01a_fetch_sra.sh <dataset> <run>
set -euo pipefail
source "$(dirname "$0")/config.sh"; DS=$1; RUN=$2; D=$ROOT/pipeline/sra/$DS; mkdir -p "$D"; F=$D/$RUN.sra
[ -s "$F.ok" ] && { echo "$RUN sra present"; exit 0; }
for try in 1 2 3 4; do
  curl -sS -L --retry 5 --retry-delay 10 -C - -o "$F" "$SRA_BASE/$RUN/$RUN" || true
  if "$SRATOOLS/vdb-validate" "$F" > "$F.validate.log" 2>&1; then md5 -q "$F" > "$F.ok"; echo "$RUN sra ok $(stat -f%z "$F")"; exit 0; fi
  [ "$try" = 4 ] && { echo "sra validate failed: $RUN" >&2; exit 1; }
done
