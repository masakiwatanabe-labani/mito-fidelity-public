#!/usr/bin/env python3
"""meta/parsed/<GSE>.samples.tsv の characteristics を key ごとに数える（確認用）。"""
import sys, csv, collections, re
for gse in sys.argv[1:]:
    print('===', gse)
    for l in open(f'meta/parsed/{gse}.series.txt'):
        if re.match(r'(Series_title|Series_pubmed_id|Series_overall_design|Series_type|Series_supplementary_file|PLATFORM|n_samples)', l) or ('SuperSeries' in l or 'SubSeries' in l): print('  ' + l.strip()[:900])
    rows = list(csv.DictReader(open(f'meta/parsed/{gse}.samples.tsv'), delimiter='\t', quoting=csv.QUOTE_NONE))
    cnt = collections.defaultdict(collections.Counter)
    for r in rows:
        cnt['gpl'][r['gpl']] += 1; cnt['library_strategy'][r['library_strategy']] += 1; cnt['channels'][r['channels']] += 1
        for f in r['fields'].split(' ; '):
            k, _, v = f.partition('=')
            if k.startswith('characteristics'):
                for kv in v.split(' | '):
                    a, _, b = kv.partition(': '); cnt[a.strip()][b.strip()] += 1
            elif k.startswith(('source_name', 'organism')): cnt[k][v] += 1
    for k, c in cnt.items():
        items = c.most_common()
        s = ', '.join(f'{a} ×{n}' for a, n in items[:14]) + (f' … (+{len(items)-14} values)' if len(items) > 14 else '')
        print(f'  [{k}] {s}'[:700])
    print('  titles:', ' / '.join(r['title'] for r in rows[:6])[:400])
