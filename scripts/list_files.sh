#!/bin/bash
# GEO の suppl/ と matrix/ のファイル名とサイズだけを一覧する（中身は取らない）。
for g in "$@"; do
  stub=$(echo "$g" | sed -E 's/[0-9]{1,3}$/nnn/')
  for d in suppl matrix; do
    curl -s -A "geo-metadata-client" "https://ftp.ncbi.nlm.nih.gov/geo/series/$stub/$g/$d/" | sed -n -E 's/.*<a href="([^"?\/][^"]*)">[^<]*<\/a> +([0-9-]+ [0-9:]+) +([0-9.]+[KMG]?).*/\1\t\3/p' | sed "s/^/$g\t$d\t/"
    sleep 0.4
  done
done
