#!/usr/bin/env python3
"""第 7 版「区間の最終確認」の 500 条件を作る。実行の前に 1 回だけ走らせ、sim/conditions_v7.tsv に書き出す。
選び方: ラテン超方格（scipy.stats.qmc.LatinHypercube、種 20261221）で 10 個のパラメータを同時に振る。範囲はこれまでの実行で使った範囲の内側。
値は小数 3 桁に丸める。これまでの実行（config_loo_*.yaml の格子）と同じ組み合わせがないことを確かめてから書き出す。
使い方: env/venv/bin/python sim/make_conditions_v7.py"""
import os, sys, itertools, numpy as np, pandas as pd, yaml
from scipy.stats import qmc
HERE = os.path.dirname(os.path.abspath(__file__)); SEED = 20261221; N = 500
RANGES = dict(rho=(0.0, 0.9), latent=(0.0, 0.3), effect=(0.4, 1.2), specific=(0.3, 2.0), a_sd=(0.0, 0.6), log2_var_mult=(-1.0, 1.0), pi_h=(0.1, 0.6), conserved=(0.6, 1.0), a_myotube=(0.2, 0.8), platform_u=(0.0, 1.0))
u = qmc.LatinHypercube(d=len(RANGES), seed=SEED).random(N); d = pd.DataFrame({k: lo + (hi - lo) * u[:, i] for i, (k, (lo, hi)) in enumerate(RANGES.items())})
d['var_mult'] = 2 ** d.pop('log2_var_mult'); d['platform'] = np.where(d.pop('platform_u') < 0.8, 'ledger', 'rnaseq'); d['n_groups'] = 4   # 台帳どおりのプラットフォームが 8 割、全部 RNA-seq が 2 割
num = [c for c in d if c not in ('platform', 'n_groups')]; d[num] = d[num].round(3); d.insert(0, 'cond', range(N))
keys = ['rho', 'latent', 'effect', 'specific', 'a_sd', 'var_mult', 'n_groups', 'platform', 'pi_h', 'conserved']; old = set()
for f in ('intervals', 'bayes', 'groups', 'human', 'scaled'):
    for blk in yaml.safe_load(open(f'{HERE}/config_loo_{f}.yaml'))['grid']['blocks']:
        ks = list(blk); old |= {tuple(dict(zip(ks, v))[k] for k in keys) for v in itertools.product(*[blk[k] for k in ks])}
new = {tuple(r[k] for k in keys) for r in d.to_dict('records')}; assert len(new) == N and not (new & old), 'overlap'
out = f'{HERE}/conditions_v7.tsv'; assert not os.path.exists(out), 'すでにある（作り直さない）'
d.to_csv(out, sep='\t', index=False); print(N, 'conditions;', len(old), 'old conditions; overlap 0'); print(d.describe().T[['min', 'mean', 'max']].round(3)); print(d.platform.value_counts())
