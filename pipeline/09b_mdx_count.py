#!/usr/bin/env python3
"""GSE156267: Dmd エクソン 23 に当たるリードを参照（エクソン 23 ± 60 塩基）にずれなしで重ね、位置ごとの塩基を数える。
参照と違う塩基が試料によって大きく分かれる位置（＝ mdx の変異の候補）を探し、その位置の塩基を試料ごとに数える。
使い方: python3 -I pipeline/09b_mdx_count.py"""
import csv, collections
D = 'pipeline/allele/GSE156267'; ref = open(f'{D}/Dmd_exon23_pm60.fa').read().split('\n')[1]; rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
man = [r for r in csv.DictReader(open('pipeline/manifests/GSE156267.tsv'), delimiter='\t')]; P = {}
for r in man:
    cnt = [collections.Counter() for _ in ref]; n = 0
    for l in open(f"{D}/{r['run']}.hits.txt"):
        s = l.strip()
        if not s or set(s) - set('ACGTN'): continue
        for q in (s, rc(s)):
            hit = None
            for i in range(0, len(q) - 20, 7):
                j = ref.find(q[i:i + 20])
                if j >= 0: hit = j - i; break
            if hit is None: continue
            mm = sum(1 for a in range(len(q)) if 0 <= hit + a < len(ref) and q[a] != ref[hit + a]); ov = sum(1 for a in range(len(q)) if 0 <= hit + a < len(ref))
            if ov >= 30 and mm <= 3:
                n += 1
                for a in range(len(q)):
                    if 0 <= hit + a < len(ref): cnt[hit + a][q[a]] += 1
            break
    P[r['run']] = (cnt, n)
# 参照と違う塩基の割合が、試料の間で 0.5 以上開く位置
cand = []
for i in range(60, len(ref) - 60):
    fr = []
    for run, (cnt, n) in P.items():
        d = sum(cnt[i].values())
        if d >= 3: fr.append(1 - cnt[i][ref[i]] / d)
    if len(fr) >= 8 and max(fr) - min(fr) >= 0.5: cand.append(i)
print('エクソン 23 の中で、参照と違う塩基の割合が試料の間で 0.5 以上開く位置（エクソン内の番号、参照の塩基）:', [(i - 59, ref[i]) for i in cand])
with open('pipeline/qc/GSE156267_mdx_site.tsv', 'w') as fh:
    fh.write('run\tgsm\ttitle\treads_on_exon23\tposition_in_exon23\tref_base\tA\tC\tG\tT\n')
    for i in cand:
        print(f'\n位置 {i - 59}（前後: {ref[i - 8:i]}[{ref[i]}]{ref[i + 1:i + 9]}）')
        for r in man:
            cnt, n = P[r['run']]; c = cnt[i]; print(f"  {r['run']} {r['title']:34s} reads {n:4d}  A {c['A']:3d} C {c['C']:3d} G {c['G']:3d} T {c['T']:3d}"); fh.write(f"{r['run']}\t{r['gsm']}\t{r['title']}\t{n}\t{i - 59}\t{ref[i]}\t{c['A']}\t{c['C']}\t{c['G']}\t{c['T']}\n")
print('\nエクソン 23 に当たったリード:', {r['run']: P[r['run']][1] for r in man})
