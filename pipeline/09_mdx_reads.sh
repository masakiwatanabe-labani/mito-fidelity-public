#!/bin/bash
# GSE156267 の 16 ランで、Dmd エクソン 23（mdx の変異がある）に当たるリードだけを抜き出す。.sra は取り直し、抜き出したあとに消す（md5 は checksums/sra_md5.tsv の値と照合）。
# 使い方: pipeline/09_mdx_reads.sh <run>
set -euo pipefail
source "$(dirname "$0")/config.sh"; RUN=$1; D=$ROOT/pipeline/allele/GSE156267; O=$D/$RUN.hits.txt; [ -s "$O.done" ] && exit 0
"$(dirname "$0")/01a_fetch_sra.sh" GSE156267_recheck "$RUN" > /dev/null; F=$ROOT/pipeline/sra/GSE156267_recheck/$RUN.sra
[ "$(cat "$F.ok")" = "$(awk -v r="$RUN" '$2==r{print $4}' "$ROOT/pipeline/checksums/sra_md5.tsv")" ] || { echo "md5 mismatch $RUN" >&2; exit 1; }
"$SRATOOLS/fasterq-dump" --split-spot --skip-technical --stdout -e 3 -t "$D/tmp_$RUN" "$F" 2> "$O.log" | python3 -I "$ROOT/pipeline/04b_filter.py" "$D/anchors.grep" > "$O" || true
rm -rf "$D/tmp_$RUN" "$F"; wc -l < "$O" > "$O.done"; echo "$RUN $(cat "$O.done")"
