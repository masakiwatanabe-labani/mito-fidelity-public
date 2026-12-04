#!/usr/bin/env python3
"""Phase 3: 階層ベイズ（補足）のマウスの部分。sim/loo_bayes.py の fit をそのまま使う。グループを 1 つ抜いて当てはめ、抜いたグループ（データセットの平均）の共通成分の係数を出す。
使い方: env/venv/bin/python analysis/07_bayes.py"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, 'analysis'); sys.path.insert(0, 'sim'); import lib_components as L, loo_bayes
G = {'Chchd10': ['GSE273310'], 'Cox10': ['GSE224780'], 'Twinkle': ['GSE199201', 'GSE18119'], 'Polg': ['CRA022003', 'GSE21189']}; N = ['GSE156267', 'GSE217928', 'GSE330085']
UT = pd.read_csv('analysis/genes/universe.tsv', sep='\t'); U = pd.Index(sorted(UT[UT.universe].ens)); C = {t: L.DS(t).fit.loc[U] for t in sum(G.values(), []) + N}
gs = lambda tags: (sum(C[t].effect.values for t in tags) / len(tags), sum(C[t]['var'].values for t in tags) / len(tags) ** 2); nn = [(C[t].effect.values, C[t]['var'].values) for t in N]; rows = []
for k in G:
    m, sd, ok = loo_bayes.fit([gs(G[j]) for j in G if j != k], nn, [gs(G[k])]); rows.append(dict(group=k, a=m, sd=sd, lower=m - 1.96 * sd, upper=m + 1.96 * sd, converged=ok)); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv('analysis/results/bayes_mouse_loo.tsv', sep='\t', index=False, float_format='%.4f')
