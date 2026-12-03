#!/usr/bin/env python3
"""使い方: xtab.py GSE key1 key2 ... （characteristics の key、または title/source）"""
import sys, csv, collections
gse, keys = sys.argv[1], sys.argv[2:]
c = collections.Counter()
for r in csv.DictReader(open(f'meta/parsed/{gse}.samples.tsv'), delimiter='\t', quoting=csv.QUOTE_NONE):
    d = {'title': r['title']}
    for f in r['fields'].split(' ; '):
        k, _, v = f.partition('=')
        if k.startswith('characteristics'):
            for kv in v.split(' | '):
                a, _, b = kv.partition(': '); d[a.strip()] = b.strip()
        else: d[k] = v
    c[tuple(d.get(k, 'NA') for k in keys)] += 1
for k, n in sorted(c.items()): print(n, *k, sep='\t')
