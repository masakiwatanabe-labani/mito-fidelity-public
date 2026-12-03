#!/usr/bin/env python3
"""NCBI E-utilities (db=gds) で検索し、GSE の要約を TSV で保存する。1 リクエストごとに 0.5 秒待つ（3 件/秒以下）。
使い方: gds_search.py label 'term' [retmax]"""
import sys, json, time, urllib.request, urllib.parse
label, term = sys.argv[1], sys.argv[2]; retmax = int(sys.argv[3]) if len(sys.argv) > 3 else 200
B = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(path, **p):
    time.sleep(0.5)
    data = urllib.parse.urlencode(dict(p, retmode='json', tool='geo_metadata_audit')).encode()
    with urllib.request.urlopen(urllib.request.Request(B + path, data=data), timeout=90) as r: return json.loads(r.read())
es = get('esearch.fcgi', db='gds', term=term, retmax=retmax)['esearchresult']
ids = es['idlist']; rows = []
for i in range(0, len(ids), 100):
    res = get('esummary.fcgi', db='gds', id=','.join(ids[i:i+100]))['result']
    for u in res['uids']:
        d = res[u]; rows.append([d['accession'], d.get('taxon', ''), str(d.get('n_samples', '')), d.get('gdstype', ''), d.get('pdat', ''), ';'.join(map(str, d.get('pubmedids', []))), d.get('title', ''), d.get('summary', '')[:600].replace('\t', ' ').replace('\n', ' ')])
with open(f'meta/esearch/{label}.tsv', 'w') as fh:
    fh.write(f'# term: {term}\n# count: {es["count"]} (retrieved {len(ids)})\naccession\ttaxon\tn_samples\tgdstype\tpdat\tpmids\ttitle\tsummary\n')
    for r in rows: fh.write('\t'.join(r) + '\n')
print(label, 'count=', es['count'], 'retrieved=', len(ids))
