#!/usr/bin/env python3
"""PRJEB73353：Twnk の 25-mer を含む cDNA 側のリードを抜き出し、内在の遺伝子座（±3 kb）と転写産物で全長が説明できるか（explained）、
できない部分を含むか（chimeric）に分ける。発現量の比較には使わない。使い方: python3 -I pipeline/07_twnk_reads.py <run> <fastq_cdna>"""
import sys
G = 'pipeline/qc/PRJEB73353_genotype'; run, fq = sys.argv[1], sys.argv[2]; K = 25
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
def fa(p):
    d = {}; n = None
    for l in open(p):
        if l[0] == '>': n = l[1:].strip(); d[n] = []
        else: d[n].append(l.strip().upper())
    return {k: ''.join(v) for k, v in d.items()}
tx = fa(f'{G}/ref/Twnk_transcripts.fa'); loc = list(fa(f'{G}/ref/Twnk_locus_pm3kb.fa').values())[0]
canon = [v for k, v in tx.items() if 'Twnk-201' in k][0]
def kset(seqs):
    S = set()
    for s in seqs:
        for t in (s, rc(s)): S.update(t[i:i + K] for i in range(len(t) - K + 1))
    return S
SEED = canon[550:2950]   # CDS（633〜2690）と 3'UTR の最初の 260 塩基。3'UTR の後半は反復配列（B1）があり、ゲノム中のリードを拾うので種にしない
KT = kset([SEED]); KA = kset(tx.values()) | kset([loc])
n = hit = 0; out = open(f'{G}/reads/{run}.twnk.tsv', 'w')
with open(fq) as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().strip(); f.readline(); f.readline(); n += 1
        ks = [s[i:i + K] for i in range(len(s) - K + 1)]
        if not any(k in KT for k in ks): continue
        hit += 1; cov = [0] * len(s)
        for i, k in enumerate(ks):
            if k in KA:
                for j in range(i, i + K): cov[j] = 1
        un = ''.join(c if not m else '.' for c, m in zip(s, cov)); nun = len(s) - sum(cov)
        # 向きをそろえて転写産物上の位置を出す
        pos = -1; strand = '?'
        for st, t in (('+', s), ('-', rc(s))):
            for i in range(0, len(t) - K + 1, 5):
                p = canon.find(t[i:i + K])
                if p >= 0: pos = p - i; strand = st; break
            if pos >= 0: break
        rest = un.replace('.', ''); tail = rest and (set(rest) <= set('A') or set(rest) <= set('T'))
        cls = 'explained' if nun == 0 else ('polyA_tail' if tail else ('chimeric' if nun >= 8 else 'mismatch'))
        out.write('\t'.join(map(str, [cls, strand, pos, nun, s, un])) + '\n')
print(run, n, hit, sep='\t')
