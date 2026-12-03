#!/usr/bin/env python3
"""salmon の quant.sf を遺伝子単位にまとめ、ランごとの定量の記録（リード数、マップ率、ライブラリの向き）と、
リードからの性別（Xist と Y 染色体の 4 遺伝子）を出す。群間の比較はしない。EV との照合がないデータ用。
使い方: env/venv/bin/python pipeline/03b_gene_level.py pipeline/manifests/<dataset>.tsv"""
import sys, csv, os, json, numpy as np
man = [r for r in csv.DictReader(open(sys.argv[1]), delimiter='\t')]; ds = man[0]['#dataset']
led = {r['gsm']: r for r in csv.DictReader(open('ledger/samples.tsv'), delimiter='\t') if r['gse'] == ds}
tx = {}; sym = {}
for l in open('pipeline/ref/gencode_M39/tx2gene.tsv'):
    t, g, s, _ = l.rstrip('\n').split('\t'); tx[t] = g; sym[g] = s
genes = sorted(set(tx.values())); gi = {g: i for i, g in enumerate(genes)}
done = [r for r in man if os.path.exists(f"pipeline/quant/{ds}/{r['run']}/quant.sf")]
NR = np.zeros((len(genes), len(done))); TPM = np.zeros_like(NR); LEN = np.zeros_like(NR); meta = []
for j, r in enumerate(done):
    wl = np.zeros(len(genes))
    with open(f"pipeline/quant/{ds}/{r['run']}/quant.sf") as fh:
        next(fh)
        for l in fh:
            name, length, eff, tpm, nr = l.rstrip('\n').split('\t'); i = gi[tx[name]]; tpm = float(tpm)
            NR[i, j] += float(nr); TPM[i, j] += tpm; wl[i] += tpm * float(eff)
    LEN[:, j] = np.where(TPM[:, j] > 0, wl / np.maximum(TPM[:, j], 1e-300), np.nan)
    mi = json.load(open(f"pipeline/quant/{ds}/{r['run']}/aux_info/meta_info.json")); lf = json.load(open(f"pipeline/quant/{ds}/{r['run']}/lib_format_counts.json"))
    meta.append(dict(r, n_reads=mi['num_processed'], pct_mapped=round(mi['percent_mapped'], 2), lib_format=lf['expected_format']))
with np.errstate(all='ignore'): ml = np.nanmean(LEN, axis=1)
ls = TPM * np.nan_to_num(ml)[:, None]; ls = ls / ls.sum(0, keepdims=True) * NR.sum(0, keepdims=True)
os.makedirs('pipeline/gene_level', exist_ok=True)
for name, M in (('numreads', NR), ('tpm', TPM), ('length_scaled', ls)):
    with open(f'pipeline/gene_level/{ds}_gene_{name}.tsv', 'w') as fh:
        fh.write('gene_id\tsymbol\t' + '\t'.join(r['run'] for r in done) + '\n')
        for g in genes: fh.write(g + '\t' + sym[g] + '\t' + '\t'.join(f'{v:.3f}' for v in M[gi[g]]) + '\n')
S = {s: g for g, s in sym.items()}; ygenes = ['Ddx3y', 'Eif2s3y', 'Kdm5d', 'Uty']
with open(f'pipeline/qc/{ds}_qc.tsv', 'w') as fh:
    fh.write('run\tgsm\ttitle\tgroup_ledger\tsex_registered\tn_reads\tpct_mapped\tlib_format\tXist_TPM\tY4_TPM_sum\tsex_from_reads\tsex_match\n')
    for j, r in enumerate(meta):
        L = led.get(r.get('gsm', ''), {}); reg = L.get('sex', 'NA'); x = TPM[gi[S['Xist']], j]; y = sum(TPM[gi[S[g]], j] for g in ygenes)
        call = 'female' if (x > 1 and y < 1) else 'male' if (y > 5 and x < 1) else 'ambiguous'          # GSE273310 と同じ線
        regn = {'m': 'male', 'f': 'female'}.get(reg.strip().lower()[:1], 'NA') if reg not in ('NA', '') else 'NA'
        fh.write('\t'.join([r['run'], r.get('gsm', 'NA'), r.get('title', 'NA'), L.get('group', 'NA'), reg, str(r['n_reads']), str(r['pct_mapped']), r['lib_format'], f'{x:.2f}', f'{y:.2f}', call, 'NA' if regn == 'NA' else ('yes' if call == regn else 'NO')]) + '\n')
print(ds, len(done), 'of', len(man), 'runs ->', f'pipeline/qc/{ds}_qc.tsv')
