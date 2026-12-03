#!/usr/bin/env python3
"""E-utilities (db=sra) で BioProject のラン情報 (runinfo CSV) を取る。メタデータのみ、リードは取らない。
使い方: sra_runinfo.py label PRJNAxxxx"""
import sys, json, time, urllib.request, urllib.parse
label, term = sys.argv[1], sys.argv[2]
B = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(path, **p):
    time.sleep(0.5)
    with urllib.request.urlopen(urllib.request.Request(B + path, data=urllib.parse.urlencode(dict(p, tool='geo_metadata_audit')).encode()), timeout=120) as r: return r.read().decode()
es = json.loads(get('esearch.fcgi', db='sra', term=term, usehistory='y', retmode='json'))['esearchresult']
csvtxt = get('efetch.fcgi', db='sra', query_key=es['querykey'], WebEnv=es['webenv'], rettype='runinfo', retmode='text')
open(f'meta/sra/{label}.runinfo.csv', 'w').write(csvtxt)
print(label, term, 'count', es['count'], 'lines', csvtxt.count('\n'))
