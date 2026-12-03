#!/usr/bin/env python3
"""GEO SOFT (brief) を読み、series の要約と sample ごとのメタデータを出す。標準ライブラリのみ。
使い方: python3 -I scripts/parse_soft.py meta/geo_soft/GSE1462.soft.txt [--samples]"""
import sys, json, collections
def parse(path):
    series = collections.OrderedDict(); samples = []; plats = {}; cur = None; kind = None
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('^'):
                k, _, v = line[1:].partition(' = ')
                kind = k
                if k == 'SAMPLE': cur = collections.OrderedDict(gsm=v); samples.append(cur)
                elif k == 'PLATFORM': cur = collections.OrderedDict(gpl=v); plats[v] = cur
                elif k == 'SERIES': cur = series; series['gse'] = v
                else: cur = None
            elif line.startswith('!') and cur is not None:
                k, _, v = line[1:].partition(' = ')
                if k.endswith('_table_begin'): cur = None; continue
                cur.setdefault(k, []).append(v)
    return series, plats, samples
if __name__ == '__main__':
    s, p, sm = parse(sys.argv[1])
    show = '--samples' in sys.argv
    g = lambda d, k: ' | '.join(d.get(k, []))
    print('==', s['gse'], g(s, 'Series_title'))
    for k in ['Series_type', 'Series_pubmed_id', 'Series_status', 'Series_overall_design', 'Series_relation', 'Series_supplementary_file']:
        if k in s: print(f'  {k}: {g(s, k)[:1500]}')
    for gpl, d in p.items(): print(f'  PLATFORM {gpl}: {g(d, "Platform_title")} [{g(d, "Platform_technology")}] {g(d, "Platform_organism")}')
    print('  n_samples:', len(sm))
    if show:
        for x in sm:
            ch = [k for k in x if k.startswith('Sample_characteristics') or k.startswith('Sample_source_name') or k.startswith('Sample_label_ch') or k.startswith('Sample_organism')]
            print('  ', x['gsm'], '|', g(x, 'Sample_title'), '|', g(x, 'Sample_platform_id'), '|', g(x, 'Sample_type'), '|ch=', g(x, 'Sample_channel_count'), '|', ' ; '.join(f"{k.replace('Sample_','')}={g(x,k)}" for k in ch))
