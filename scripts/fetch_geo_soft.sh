#!/bin/bash
# GEO の SOFT（view=brief: データ表なし、メタデータのみ）を取得する。1 件ごとに 1 秒待つ。
# 使い方: scripts/fetch_geo_soft.sh GSE1462 GSE43698 ...
out=meta/geo_soft
for g in "$@"; do
  f="$out/$g.soft.txt"
  if [ ! -s "$f" ]; then
    curl -s -A "geo-metadata-client" "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$g&targ=all&form=text&view=brief" -o "$f"
    sleep 1
  fi
  echo "$g $(wc -c < "$f") bytes, samples=$(grep -c '^\^SAMPLE' "$f")"
done
