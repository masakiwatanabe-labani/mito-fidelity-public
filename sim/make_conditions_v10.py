#!/usr/bin/env python3
"""第 10 版「実測値に近い条件での確認」の 40 条件を作る。実行の前に 1 回だけ走らせ、sim/conditions_v10.tsv に書き出す。
ラテン超方格（種 20261263）。範囲は sim/DESIGN.md 23 節（マウスの実測値と試し実行の診断から決めた）。第 7 版の 500 条件と重ならないことを確かめる。
使い方: env/venv/bin/python sim/make_conditions_v10.py"""
import os, numpy as np, pandas as pd
from scipy.stats import qmc
HERE = os.path.dirname(os.path.abspath(__file__)); SEED = 20261263; N = 40
RANGES = dict(rho=(0.4, 0.9), latent=(0.0, 0.3), effect=(0.4, 1.2), specific=(0.9, 1.5), a_sd=(0.35, 0.7), log2_var_mult=(-1.0, 1.0), pi_h=(0.1, 0.6), conserved=(0.6, 1.0), a_myotube=(0.2, 0.8))
u = qmc.LatinHypercube(d=len(RANGES), seed=SEED).random(N); d = pd.DataFrame({k: lo + (hi - lo) * u[:, i] for i, (k, (lo, hi)) in enumerate(RANGES.items())})
d['var_mult'] = 2 ** d.pop('log2_var_mult'); d = d.round(3); d['platform'] = 'ledger'; d['n_groups'] = 4; d.insert(0, 'cond', range(N))
keys = ['rho', 'latent', 'effect', 'specific', 'a_sd', 'var_mult', 'pi_h', 'conserved', 'a_myotube']
old = pd.concat([pd.read_csv(f'{HERE}/conditions_v7.tsv', sep='\t'), pd.read_csv(f'{HERE}/conditions_v9.tsv', sep='\t')]); assert not set(map(tuple, d[keys].values)) & set(map(tuple, old[keys].values)), 'overlap'
out = f'{HERE}/conditions_v10.tsv'; assert not os.path.exists(out), 'すでにある（作り直さない）'
d.to_csv(out, sep='\t', index=False); print(d.describe().T[['min', 'mean', 'max']].round(3))
