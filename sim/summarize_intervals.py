#!/usr/bin/env python3
"""区間の比較の要約。使い方: env/venv/bin/python sim/summarize_intervals.py [sim/results_v2/intervals]"""
import sys, pandas as pd, numpy as np
base = sys.argv[1] if len(sys.argv) > 1 else 'sim/results_v2/intervals'
d = pd.read_csv(base + '.tsv', sep='\t'); print(len(d), 'conditions; reps_ok', d.reps_ok.min(), '-', d.reps_ok.max())
M = ['analytic', 'boot_pct', 'boot_basic', 'boot_norm', 'boot2_pct', 'boot2_basic', 'boot2_norm', 'perm', 'bayes_normal', 'bayes_spikeslab']
COV = ['m0_A', 'h1_A', 'mm_A', 'hm_A', 'ic_A', 'hdn_A', 'mm_B', 'hm_B']; PR = ['P1', 'P2', 'P3m', 'P3h', 'P5']
def table(sub, how):
    rows = []
    for m in M:
        r = {'method': m}
        for k in COV:
            c = f'{m}_cover_{k}'; r['cov_' + k] = getattr(sub[c], how)() if c in sub else np.nan
        for p in PR:
            for s in ('null', 'alt'):
                c = f'{m}_{p}_{s}'; r[f'{p}_{s}'] = getattr(sub[c], 'max' if (how == 'min' and s == 'null') else how)() if c in sub else np.nan
        rows.append(r)
    return pd.DataFrame(rows).set_index('method')
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.float_format', '{:.2f}'.format)
out = []
def emit(title, t): print('\n==', title); print(t.to_string()); t2 = t.copy(); t2.insert(0, 'subset', title); out.append(t2.reset_index())
emit('all: mean over conditions', table(d, 'mean'))
emit('all: worst condition (coverage/power = min, false positive = max)', table(d, 'min'))
for col in ('twobytwo', 'latent', 'rho', 'effect'):
    for v, sub in d.groupby(col): emit(f'{col}={v}: mean', table(sub, 'mean'))
pd.concat(out).to_csv(base + '_summary.tsv', sep='\t', index=False, float_format='%.3f')
sec = d[[c for c in d.columns if c.startswith('sec_')]].mean(); print('\nseconds per rep:'); print(sec.to_string())
x = d[[c for c in d.columns if 'shift' in c or 'fail' in c or c.startswith('ratio') or '_ratio_' in c]].agg(['min', 'mean', 'max']).T; print(x.to_string())
x.to_csv(base + '_summary_misc.tsv', sep='\t', float_format='%.3f')
