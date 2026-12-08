#!/bin/bash
# POST HOC item 8-2 (prereg/POSTHOC_PLAN.md version 1.1): reads of one run of GSE156267 that contain a 22-base anchor from the
# floxed (deleted) miR-133b stem-loop region +/- 60 bases. Same procedure as pipeline/09_mdx_reads.sh (that file is not edited).
# The .sra is fetched again into pipeline/sra/GSE156267_mir133b (pipeline/01a_fetch_sra.sh), its md5 is compared with
# pipeline/checksums/sra_md5.tsv, and it is deleted after extraction.
# Usage: analysis/posthoc/08b_mir133b_reads.sh <run>
set -euo pipefail
source "$(dirname "$0")/../../pipeline/config.sh"; RUN=$1; D=$ROOT/analysis/posthoc/08_reads; O=$D/$RUN.hits.txt; [ -s "$O.done" ] && exit 0
"$ROOT/pipeline/01a_fetch_sra.sh" GSE156267_mir133b "$RUN" > /dev/null; F=$ROOT/pipeline/sra/GSE156267_mir133b/$RUN.sra
[ "$(cat "$F.ok")" = "$(awk -v r="$RUN" '$2==r{print $4}' "$ROOT/pipeline/checksums/sra_md5.tsv")" ] || { echo "md5 mismatch $RUN" >&2; exit 1; }
"$SRATOOLS/fasterq-dump" --split-spot --skip-technical --stdout -e 3 -t "$D/tmp_$RUN" "$F" 2> "$O.log" | python3 -I "$ROOT/pipeline/04b_filter.py" "$D/anchors.grep" > "$O" || true
rm -rf "$D/tmp_$RUN" "$F"; wc -l < "$O" > "$O.done"; echo "$RUN $(cat "$O.done")"
