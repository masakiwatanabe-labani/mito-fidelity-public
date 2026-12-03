#!/usr/bin/env python3
"""全 SOFT を meta/parsed/<GSE>.samples.tsv（1 行 1 サンプル）と <GSE>.series.txt にする。"""
import sys, glob, os, importlib.util
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('parse_soft', os.path.join(here, 'parse_soft.py')); ps = importlib.util.module_from_spec(spec); spec.loader.exec_module(ps)
for path in sys.argv[1:]:
    s, p, sm = ps.parse(path); gse = s['gse']; g = lambda d, k: ' | '.join(d.get(k, []))
    with open(f'meta/parsed/{gse}.series.txt', 'w') as fh:
        for k, v in s.items():
            if k == 'gse' or k.startswith('Series_sample_id') or k.startswith('Series_contact') or k.startswith('Series_contributor'): continue
            fh.write(f'{k}: {" | ".join(v)}\n')
        for gpl, d in p.items(): fh.write(f'PLATFORM {gpl}: {g(d,"Platform_title")} [{g(d,"Platform_technology")}] {g(d,"Platform_organism")}\n')
        fh.write(f'n_samples: {len(sm)}\n')
    with open(f'meta/parsed/{gse}.samples.tsv', 'w') as fh:
        fh.write('gsm\ttitle\tgpl\ttype\tchannels\tlibrary_strategy\tfields\n')
        for x in sm:
            ks = [k for k in x if k.startswith(('Sample_characteristics', 'Sample_source_name', 'Sample_label_ch', 'Sample_organism', 'Sample_description', 'Sample_relation'))]
            fh.write('\t'.join([x['gsm'], g(x,'Sample_title'), g(x,'Sample_platform_id'), g(x,'Sample_type'), g(x,'Sample_channel_count'), g(x,'Sample_library_strategy'), ' ; '.join(f"{k.replace('Sample_','')}={g(x,k)}" for k in ks)]).replace('\r',' ') + '\n')
