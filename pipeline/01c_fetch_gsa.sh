#!/bin/bash
# GSA（CNCB）の fastq.gz を 1 個取得し、md5sum.txt と照合する。使い方: pipeline/01c_fetch_gsa.sh <CRA> <md5> <相対パス>
# 取得口は FTP（ftp://download.big.ac.cn/gsa4/）。HTTPS は 1 本 0.25 MB/秒ほどだった。
set -uo pipefail
source "$(dirname "$0")/config.sh"; CRA=$1; MD5=$2; P=${3#./}; D=$ROOT/pipeline/gsa/$CRA; F=$D/$(basename "$P")
[ -s "$F.ok" ] && { echo "$(basename "$P") present"; exit 0; }
for try in 1 2 3 4 5 6 7 8; do
  curl -sS --retry 3 --retry-delay 20 -C - -o "$F" "ftp://download.big.ac.cn/gsa4/$CRA/$P" || true
  if [ "$(md5 -q "$F" 2>/dev/null)" = "$MD5" ]; then echo "$MD5" > "$F.ok"; echo "$(basename "$P") gsa ok $(stat -f%z "$F")"; exit 0; fi
done
echo "gsa fetch failed: $P" >&2; exit 1
