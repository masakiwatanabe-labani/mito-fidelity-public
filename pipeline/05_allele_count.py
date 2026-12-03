#!/usr/bin/env python3
"""04_allele_reads.sh が抜き出したリードを、Chchd10 G54（ヒト G58 に当たる）と Dele1 エクソン 2 の部位で分類して数える。
使い方: python3 -I pipeline/05_allele_count.py pipeline/manifests/GSE273310_muscle.tsv  → pipeline/qc/<dataset>_muscle_allele.tsv

- Chchd10: コドン GGC = 野生型、AGA = G58R（ノックイン。4 コドン下流の GGG→GGC の同義置換を伴う）。それ以外は other。
- Dele1: ガイド部位に 14 塩基の欠失（...TGGCTTCC[GTGGGATAACGCCC]AAACCCAC...）。欠失なし = wt、あり = del。
- 数えているのはリード（ペアの両方が部位をまたげば 2 回数える）。
- 「登録と合わないリード」と言えるのは、(1) Chchd10+/+ の試料の G58R リード、(2) Dele1-/- の試料の野生型リード、だけ。
  Dele1+ は原著で「+/+ または +/-」なので、欠失リードがあっても混入の証拠にならない。G58R/+ の野生型リードも同じ。
"""
import sys, csv, os, collections
def rc(s): return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
A = {l.split('\t')[0]: l.split('\t')[1] for l in open(f'{ROOT}/pipeline/allele/anchors.tsv').read().splitlines()}
def classify(seq):
    out = []
    i, j = seq.find(A['C10_L']), seq.find(A['C10_R'])
    cod = None
    if i >= 0 and len(seq) >= i + 31 and seq[i + 20:i + 28] == 'TAGCCGTG': cod = seq[i + 28:i + 31]
    elif j >= 15 and seq[j - 12:j - 3] == 'TCAGCTGTA': cod = seq[j - 15:j - 12]
    if cod: out.append(('c10', 'wt' if cod == 'GGC' else 'G58R' if cod == 'AGA' else 'other'))
    elif i >= 0 or j >= 0: out.append(('c10', 'short'))
    i, j = seq.find(A['D1_L']), seq.find(A['D1_R']); cl = None
    if i >= 0 and len(seq) >= i + 32:
        k = seq[i + 20:i + 32]; cl = 'wt' if k == 'TGGCTTCCGTGG' else 'del' if k == 'TGGCTTCCAAAC' else 'other'
    elif j >= 16:
        k = seq[j - 16:j]; cl = 'wt' if k == 'TAACGCCCAAACCCAC' else 'del' if k == 'TGGCTTCCAAACCCAC' else 'other'
    if cl: out.append(('d1', cl))
    elif i >= 0 or j >= 0: out.append(('d1', 'short'))
    return out
man = sys.argv[1]; rows = [r for r in csv.DictReader(open(man), delimiter='\t')]; ds = rows[0]['#dataset']
qc = {r['run']: r for r in csv.DictReader(open(f'{ROOT}/pipeline/qc/{ds}_muscle_qc.tsv'), delimiter='\t')}
cols = ['c10_wt', 'c10_G58R', 'c10_other', 'c10_short', 'd1_wt', 'd1_del', 'd1_other', 'd1_short']
with open(f'{ROOT}/pipeline/qc/{ds}_muscle_allele.tsv', 'w') as fh:
    fh.write('\t'.join(['run', 'title', 'group', 'sex_registered', 'n_reads'] + cols + ['frac_G58R', 'frac_d1_wt', 'mismatch_reads', 'mismatch_frac', 'mismatch_basis', 'Xist_TPM', 'Y4_TPM_sum', 'sex_from_reads']) + '\n')
    for r in rows:
        f = f"{ROOT}/pipeline/allele/{ds}/{r['run']}.hits.txt"
        if not os.path.exists(f + '.done'): continue
        c = collections.Counter()
        for l in open(f):
            s = l.strip(); fw = any(A[k] in s for k in A); seq = s if fw else rc(s)
            for site, cl in classify(seq): c[f'{site}_{cl}'] += 1
        n10 = c['c10_wt'] + c['c10_G58R']; nd = c['d1_wt'] + c['d1_del']; g = r['group']; basis = []; mm = tot = 0
        if g.startswith('Chchd10+/+'): mm += c['c10_G58R']; tot += n10; basis.append('G58R reads in Chchd10+/+')
        if 'Dele1-/-' in g: mm += c['d1_wt']; tot += nd; basis.append('wt reads in Dele1-/-')
        q = qc[r['run']]
        fh.write('\t'.join(map(str, [r['run'], r['title'], g, r['sex'], q['n_reads']] + [c[k] for k in cols] + [f'{c["c10_G58R"] / n10:.4f}' if n10 else 'NA', f'{c["d1_wt"] / nd:.4f}' if nd else 'NA', mm if basis else 'NA', (f'{mm / tot:.4f}' if tot else 'NA') if basis else 'NA', '; '.join(basis) or 'not testable', q['Xist_TPM'], q['Y4_TPM_sum'], q['sex_from_reads']])) + '\n')
print('written', f'{ROOT}/pipeline/qc/{ds}_muscle_allele.tsv')
