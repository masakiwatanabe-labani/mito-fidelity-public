#!/usr/bin/env python3
"""第 9 版（1 成分の設計）の 500 条件。実行の前に 1 回だけ走らせ、sim/conditions_v9.tsv に書き出す。
ラテン超方格（種 20261251）で 14 個のパラメータを同時に振る。これまでの条件（格子 98 通りと conditions_v7.tsv の 500）と、共通のパラメータの組が重ならないことを確かめる。"""
import os, itertools, numpy as np, pandas as pd, yaml
from scipy.stats import qmc
HERE = os.path.dirname(os.path.abspath(__file__)); SEED = 20261251; N = 500
RANGES = dict(rho=(0.0, 0.9), latent=(0.0, 0.3), effect=(0.4, 1.2), specific=(0.3, 2.0), a_sd=(0.0, 0.6), log2_var_mult=(-1.0, 1.0), pi_h=(0.1, 0.6), conserved=(0.6, 1.0), a_myotube=(0.2, 0.8), platform_u=(0.0, 1.0),
              b_mito=(0.0, 1.0), b_human=(0.0, 1.0), delta_n=(-0.5, 0.5), b_ex=(-0.5, 0.5))
u = qmc.LatinHypercube(d=len(RANGES), seed=SEED).random(N); d = pd.DataFrame({k: lo + (hi - lo) * u[:, i] for i, (k, (lo, hi)) in enumerate(RANGES.items())})
d['var_mult'] = 2 ** d.pop('log2_var_mult'); d['platform'] = np.where(d.pop('platform_u') < 0.8, 'ledger', 'rnaseq'); num = [c for c in d if c != 'platform']; d[num] = d[num].round(3); d.insert(0, 'cond', range(N))
keys = ['rho', 'latent', 'effect', 'specific', 'a_sd', 'var_mult', 'platform', 'pi_h', 'conserved']; old = set()
for f in ('intervals', 'bayes', 'groups', 'human', 'scaled'):
    for blk in yaml.safe_load(open(f'{HERE}/config_loo_{f}.yaml'))['grid']['blocks']:
        ks = list(blk); old |= {tuple(dict(zip(ks, v))[k] for k in keys) for v in itertools.product(*[blk[k] for k in ks])}
v7 = pd.read_csv(f'{HERE}/conditions_v7.tsv', sep='\t'); old |= {tuple(r[k] for k in keys) for r in v7.to_dict('records')}
new = {tuple(r[k] for k in keys) for r in d.to_dict('records')}; assert len(new) == N and not (new & old), 'overlap'
out = f'{HERE}/conditions_v9.tsv'; assert not os.path.exists(out), 'すでにある（作り直さない）'; d.to_csv(out, sep='\t', index=False); print(N, 'conditions;', len(old), 'old; overlap 0'); print(d.describe().T[['min', 'mean', 'max']].round(3))
