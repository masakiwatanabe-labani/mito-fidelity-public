#!/bin/bash
# POST HOC item 12 (prereg/POSTHOC_PLAN.md, version 1.4): retrieval of the GEO supplementary files (raw arrays) of the array series
# used in the analysis. Destination analysis/posthoc/12_raw/ (not committed). List of files, sizes, md5 and time of retrieval:
# analysis/posthoc/12a_files.tsv. A series without a RAW archive or without CEL files is recorded as such.
# Usage (from the repository root): bash analysis/posthoc/12a_fetch_raw.sh
set -u
D=analysis/posthoc/12_raw; OUT=analysis/posthoc/12a_files.tsv; mkdir -p "$D"
printf 'series\tplatform\tfile\tkind\tsize_bytes\tmd5\tretrieved_JST\turl_or_archive\tnote\n' > "$OUT"
for x in GSE38417:GPL570 GSE109178:GPL570 GSE18715:GPL570 GSE6011:GPL96 GSE1462:GPL96 GSE18119:GPL1261 GSE21189:GPL1261; do
  g=${x%%:*}; p=${x##*:}; stub="${g:0:$((${#g}-3))}nnn"; url="https://ftp.ncbi.nlm.nih.gov/geo/series/$stub/$g/suppl/${g}_RAW.tar"; f="$D/${g}_RAW.tar"
  if [ ! -s "$f" ]; then curl -sS -f -L --retry 3 -o "$f" "$url" || { rm -f "$f"; printf '%s\t%s\t%s\tarchive\t\t\t%s\t%s\tnot retrieved (no RAW archive at this address)\n' "$g" "$p" "${g}_RAW.tar" "$(TZ=Asia/Tokyo date '+%F %T')" "$url" >> "$OUT"; continue; }; fi
  t=$(TZ=Asia/Tokyo date -r "$f" '+%F %T'); printf '%s\t%s\t%s\tarchive\t%s\t%s\t%s\t%s\t\n' "$g" "$p" "${g}_RAW.tar" "$(stat -f %z "$f")" "$(md5 -q "$f")" "$t" "$url" >> "$OUT"
  mkdir -p "$D/$g"; tar -xf "$f" -C "$D/$g"
  n=0
  for m in "$D/$g"/*; do
    b=$(basename "$m"); k=other; case "$(echo "$b" | tr 'A-Z' 'a-z')" in *.cel.gz|*.cel) k=CEL; n=$((n+1));; esac
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t\n' "$g" "$p" "$b" "$k" "$(stat -f %z "$m")" "$(md5 -q "$m")" "$t" "${g}_RAW.tar" >> "$OUT"
  done
  [ "$n" -eq 0 ] && printf '%s\t%s\t\tnote\t\t\t%s\t%s\tno CEL file in the archive\n' "$g" "$p" "$t" "${g}_RAW.tar" >> "$OUT"
  echo "$g: $n CEL files"
done
