#!/usr/bin/env python3
"""Europe PMC REST で論文を引き、全文 XML があれば保存してタグを外したテキストも作る。
使い方: fetch_epmc.py label 'query'   （query 例: EXT_ID:33128823 AND SRC:MED / DOI:"10.1038/..."）"""
import sys, json, re, time, urllib.request, urllib.parse, html, os
label, q = sys.argv[1], sys.argv[2]
def get(u):
    req = urllib.request.Request(u, headers={'User-Agent': 'metadata-client'})
    with urllib.request.urlopen(req, timeout=60) as r: return r.read()
u = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&pageSize=3&query=' + urllib.parse.quote(q)
res = json.loads(get(u))['resultList']['result']
if not res: print(label, 'NOT FOUND'); sys.exit()
r = res[0]
info = {k: r.get(k) for k in ['id', 'source', 'pmid', 'pmcid', 'doi', 'title', 'authorString', 'journalTitle', 'pubYear', 'isOpenAccess', 'inEPMC', 'hasTextMinedTerms']}
json.dump(r, open(f'meta/epmc/{label}.core.json', 'w'), indent=1)
print(label, '|', info['pmid'], info['pmcid'], info['doi'], '|', (info['title'] or '')[:110], '|', (info['authorString'] or '')[:40], info['pubYear'], '| OA', info['isOpenAccess'])
if info['pmcid']:
    time.sleep(0.4)
    try:
        x = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{info['pmcid']}/fullTextXML").decode('utf-8', 'replace')
        open(f'meta/epmc/{label}.xml', 'w').write(x)
        t = re.sub(r'<(/?)(p|title|sec|td|tr|caption|ref)[^>]*>', '\n', x); t = html.unescape(re.sub(r'<[^>]+>', ' ', t)); t = re.sub(r'[ \t]+', ' ', t)
        open(f'meta/epmc/{label}.txt', 'w').write(t); print('   fulltext chars:', len(t))
    except Exception as e: print('   fulltext FAILED:', e)
else: print('   no PMCID -> no full text in Europe PMC')
