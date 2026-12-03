#!/usr/bin/env python3
"""本番（第 5 版、eiv2 ＋ GSE198229）の要約。使い方: env/venv/bin/python sim/summarize_main_v3.py [sim/results_v2/main] [methods...]"""
import sys, pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
base = sys.argv[1] if len(sys.argv) > 1 else 'sim/results_v2/main'; M = sys.argv[2:] or ['analytic', 'perm']
d = pd.read_csv(base + '.tsv', sep='\t'); pd.set_option('display.width', 250, 'display.max_columns', 60, 'display.float_format', '{:.2f}'.format)
print(len(d), 'conditions; reps_ok', d.reps_ok.min(), '-', d.reps_ok.max())
PR = ['P1', 'P2', 'P3m', 'P3h', 'P5']; COV = ['m0_A', 'h1_A', 'mm_A', 'hm_A', 'ic_A', 'hdn_A']
cols = [f'ratio_{k}' for k in ('m0_A', 'mm_A', 'hm_A', 'ic_A')] + [f'{m}_{p}_{s}' for m in M for p in PR for s in ('null', 'alt') if f'{m}_{p}_{s}' in d] + [f'{m}_cover_{k}' for m in M for k in COV if f'{m}_cover_{k}' in d]
def rng_tab(keys, name):
    g = d.groupby(keys)[cols]; t = pd.concat({'min': g.min(), 'mean': g.mean(), 'max': g.max()}, axis=1).swaplevel(axis=1).sort_index(axis=1)
    t.to_csv(f'{base}_summary_{name}.tsv', sep='\t', float_format='%.3f'); return g
for keys, name in ((['rho'], 'by_rho'), (['pi_d'], 'by_pid'), (['pi_d', 'effect'], 'by_pid_effect'), (['twobytwo', 'effect'], 'by_design'), (['contamination', 'conserved'], 'by_contam_conserved'), (['latent'], 'by_latent'), (['rho', 'effect', 'twobytwo'], 'by_rho_effect_design')):
    g = rng_tab(keys, name)
    for stat in ('min', 'mean', 'max'):
        print(f'\n== {name}: {stat}'); x = getattr(g, stat)(); x.columns = [c.replace('analytic', 'an').replace('bayes_normal', 'bn').replace('boot2_pct', 'b2').replace('cover', 'cv') for c in x.columns]; print(x.to_string())
# 図
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
for (e, t), s in d.groupby(['effect', 'twobytwo']): ax[0].plot(*zip(*s.groupby('rho').ratio_mm_A.mean().items()), marker='o', label=f'effect {e}, 2x2 {t}')
ax[0].axhline(1, color='gray', lw=0.8); ax[0].set_xlabel('rho (correlation of the two components)'); ax[0].set_ylabel('estimate / truth (pooled mouse mito, eiv2)'); ax[0].legend(fontsize=7); ax[0].set_title('Bias')
for m in M:
    for p, ls in (('P1', '-'), ('P2', '--'), ('P3h', ':'), ('P5', '-.')):
        if f'{m}_{p}_null' in d: ax[1].plot(*zip(*d.groupby('rho')[f'{m}_{p}_null'].mean().items()), ls=ls, marker='o', label=f'{m} {p}')
ax[1].axhline(0.025, color='gray', lw=0.8); ax[1].set_xlabel('rho'); ax[1].set_ylabel('false positive rate (nominal 0.025)'); ax[1].legend(fontsize=7); ax[1].set_title('False positives')
for m in M:
    for p, ls in (('P2', '--'), ('P3h', ':')):
        if f'{m}_{p}_alt' in d:
            for e, s in d.groupby('effect'): ax[2].plot(*zip(*s.groupby('pi_d')[f'{m}_{p}_alt'].mean().items()), ls=ls, marker='o', label=f'{m} {p}, effect {e}')
ax[2].axhline(0.8, color='gray', lw=0.8); ax[2].set_xlabel('pi_d (DELE1-dependent coefficient, G58R = 1)'); ax[2].set_ylabel('power'); ax[2].legend(fontsize=7); ax[2].set_title('Human power')
plt.tight_layout(); plt.savefig(base + '_overview.png', dpi=130)
