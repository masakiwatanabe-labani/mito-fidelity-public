#!/usr/bin/env python3
"""salmon の quant.sf を遺伝子単位にまとめ、(1) Lin 2024 の Dataset EV のカウントとのサンプルごとの相関、
(2) リードから判定した性別と登録値の照合、を出す。群間の比較はしない。
使い方: env/venv/bin/python pipeline/03_gene_level_and_qc.py pipeline/manifests/GSE273310_muscle.tsv"""
import sys, csv, os, numpy as np
from scipy import stats
man = [r for r in csv.DictReader(open(sys.argv[1]), delimiter='\t')]; ds = man[0]['#dataset']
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
    import json; mi = json.load(open(f"pipeline/quant/{ds}/{r['run']}/aux_info/meta_info.json")); lf = json.load(open(f"pipeline/quant/{ds}/{r['run']}/lib_format_counts.json"))
    meta.append(dict(r, n_reads=mi['num_processed'], pct_mapped=round(mi['percent_mapped'], 2), lib_format=lf['expected_format']))
# tximport の lengthScaledTPM に当たる値（TPM × 遺伝子の平均長 を、サンプルのリード数に合わせる）
ml = np.nanmean(LEN, axis=1); ls = TPM * np.nan_to_num(ml)[:, None]; ls = ls / ls.sum(0, keepdims=True) * NR.sum(0, keepdims=True)
for name, M in (('numreads', NR), ('tpm', TPM), ('length_scaled', ls)):
    with open(f'pipeline/gene_level/{ds}_muscle_gene_{name}.tsv', 'w') as fh:
        fh.write('gene_id\tsymbol\t' + '\t'.join(r['title'] for r in done) + '\n')
        for g in genes: fh.write(g + '\t' + sym[g] + '\t' + '\t'.join(f'{v:.3f}' for v in M[gi[g]]) + '\n')
# (1) EV との一致
ev = {}
for f in ('sim/variance_sources/EV7_gastro_length_scaled_counts.tsv', 'sim/variance_sources/EV8_TA_length_scaled_counts.tsv'):
    rows = list(csv.reader(open(f), delimiter='\t')); h = rows[0]
    for c in range(3, len(h)): ev[h[c]] = {r[1]: float(r[c] or 0) for r in rows[1:]}
base = {g.split('.')[0]: g for g in genes}
# (2) 性別: Xist と Y 染色体の 4 遺伝子の TPM
S = {s: g for g, s in sym.items()}; ygenes = ['Ddx3y', 'Eif2s3y', 'Kdm5d', 'Uty']
with open(f'pipeline/qc/{ds}_muscle_qc.tsv', 'w') as fh:
    fh.write('run\tgsm\ttitle\tmuscle\tgroup\tsex_registered\tn_reads\tpct_mapped\tlib_format\tn_genes_compared\tpearson_log2_vs_EV\tspearman_vs_EV\tpearson_log2_other_sample_median\tXist_TPM\tY4_TPM_sum\tsex_from_reads\tsex_match\n')
    for j, r in enumerate(meta):
        e = ev.get(r['title']); out = ['NA'] * 4
        if e:
            ids = [b for b in e if b in base]; a = np.array([ls[gi[base[b]], j] for b in ids]); bb = np.array([e[b] for b in ids]); keep = (a + bb) > 0
            pr = np.corrcoef(np.log2(a[keep] + 1), np.log2(bb[keep] + 1))[0, 1]; sp = stats.spearmanr(a[keep], bb[keep])[0]
            # 取り違えの確認: 同じ筋のほかのサンプルの EV との相関の中央値
            oth = [np.corrcoef(np.log2(a[keep] + 1), np.log2(np.array([ev[t][b] for b in ids])[keep] + 1))[0, 1] for t in ev if t != r['title'] and t[:2] == r['title'][:2]]
            out = [str(int(keep.sum())), f'{pr:.4f}', f'{sp:.4f}', f'{np.median(oth):.4f}']
        x = TPM[gi[S['Xist']], j]; y = sum(TPM[gi[S[g]], j] for g in ygenes); call = 'female' if (x > 1 and y < 1) else 'male' if (y > 5 and x < 1) else 'ambiguous'   # はじめの線は x > 5。27 本を見たあとで x > 1 に下げた（雌の Xist が 1.7〜4.9 TPM だったため）
        fh.write('\t'.join([r['run'], r['gsm'], r['title'], r['muscle'], r['group'], r['sex'], str(r['n_reads']), str(r['pct_mapped']), r['lib_format']] + out + [f'{x:.2f}', f'{y:.2f}', call, 'yes' if call == r['sex'] else 'NO']) + '\n')
print(len(done), 'of', len(man), 'runs summarized ->', f'pipeline/qc/{ds}_muscle_qc.tsv')
