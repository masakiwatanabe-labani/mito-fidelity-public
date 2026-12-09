#!/bin/bash
# Fetches again the third-party files that are not distributed with this repository (full texts and supplementary files of
# articles, and a few database records; list, sources and md5 sums in meta/THIRD_PARTY_SOURCES.md, section 1), and compares
# each file with the md5 recorded there. A file whose source has changed since 2026-12 is kept as fetched and reported as
# "md5 differs"; nothing is adjusted to make it match. No analysis script reads these files.
# Usage (from the repository root): bash meta/fetch_third_party.sh
# Requests to NCBI and Europe PMC are spaced by 0.5 s. curl, unzip, python3 and md5 (macOS) or md5sum are needed.
set -u
cd "$(dirname "$0")/.."
SRC=meta/THIRD_PARTY_SOURCES.md
UA="metadata-client"
ok=0; diff=0; fail=0
md5of() { if command -v md5 >/dev/null 2>&1; then md5 -q "$1"; else md5sum "$1" | cut -d' ' -f1; fi; }
want() { grep -F "| \`$1\` |" "$SRC" | head -1 | sed -E 's/.*\| `([0-9a-f]{32})` \|.*/\1/'; }
check() {   # path
  if [ ! -s "$1" ]; then echo "NOT FETCHED   $1"; fail=$((fail+1)); return; fi
  local w; w=$(want "$1"); local g; g=$(md5of "$1")
  if [ "$w" = "$g" ]; then echo "ok            $1"; ok=$((ok+1)); else echo "md5 differs   $1 (recorded $w, fetched $g)"; diff=$((diff+1)); fi
}
get() {     # url path
  mkdir -p "$(dirname "$2")"; curl -sS -L --fail -A "$UA" -o "$2" "$1" || rm -f "$2"; sleep 0.5
}
totxt() {   # xml txt : the conversion of scripts/fetch_epmc.py
  [ -s "$1" ] && python3 - "$1" "$2" <<'PY'
import re, html, sys
x = open(sys.argv[1], encoding='utf-8', errors='replace').read()
t = re.sub(r'<(/?)(p|title|sec|td|tr|caption|ref)[^>]*>', '\n', x); t = html.unescape(re.sub(r'<[^>]+>', ' ', t)); t = re.sub(r'[ \t]+', ' ', t)
open(sys.argv[2], 'w').write(t)
PY
}
EPMC=https://www.ebi.ac.uk/europepmc/webservices/rest
# 1. full texts from Europe PMC, with their text versions
for p in PMC9170171 PMC13493467 PMC9458463 PMC13072105 PMC5511143; do
  get "$EPMC/$p/fullTextXML" meta/agent_A2/raw/$p.xml; totxt meta/agent_A2/raw/$p.xml meta/agent_A2/raw/$p.txt
  check meta/agent_A2/raw/$p.xml; check meta/agent_A2/raw/$p.txt
done
f=meta/agent_v6_proteome/epmc_PMC10331581_fulltext
get "$EPMC/PMC10331581/fullTextXML" $f.xml; totxt $f.xml $f.txt; check $f.xml; check $f.txt
# 2. NCBI E-utilities (PubMed Central)
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=3937154&retmode=xml" meta/kalko2014/PMC3937154.xml; check meta/kalko2014/PMC3937154.xml
get "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=1308896&retmode=xml" meta/prjeb73353/PMC1308896.efetch.xml; check meta/prjeb73353/PMC1308896.efetch.xml
# 3. supplementary material of Quiros et al. 2017 (archive that holds the PDF and an archive of the tables)
q=meta/gene_sets/quiros2017
get "$EPMC/PMC5496626/supplementaryFiles?includeInlineImage=false" $q/suppl.zip
if [ -s $q/suppl.zip ]; then
  unzip -o -q -j $q/suppl.zip -d $q 2>/dev/null
  [ -s $q/JCB_201702058_TablesS3-S8.zip ] && unzip -o -q $q/JCB_201702058_TablesS3-S8.zip -d $q 2>/dev/null
fi
check $q/JCB_201702058_sm.pdf
for i in 3 4 5 6 7 8; do check $q/JCB_201702058_TablesS3-S8/JCB_201702058_TableS$i.xlsx; done
# 4. records
get "$EPMC/search?format=json&resultType=core&query=EXT_ID%3A37222423%20AND%20SRC%3AMED" meta/agent_v6_proteome/epmc_southwell2023_core.json; check meta/agent_v6_proteome/epmc_southwell2023_core.json
get "https://api.github.com/repos/Hirriririir/Myopathy_spectrum/git/trees/HEAD?recursive=1" meta/files/github_Myopathy_spectrum_tree.json; check meta/files/github_Myopathy_spectrum_tree.json
for a in PXD020181 PXD033029 PXD039029; do
  get "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/$a" meta/agent_v6_proteome/pride_${a}_project.json; check meta/agent_v6_proteome/pride_${a}_project.json
done
get "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199201&targ=self&form=text&view=brief" meta/agent_v6_proteome/geo_GSE199201_brief.txt; check meta/agent_v6_proteome/geo_GSE199201_brief.txt
echo "identical to the recorded md5: $ok; fetched but different: $diff; not fetched: $fail (of $((ok+diff+fail)))"
