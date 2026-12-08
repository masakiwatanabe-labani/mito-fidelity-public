#!/usr/bin/env python3
"""POST HOC item 1 (prereg/POSTHOC_PLAN.md): how often "no effect of meaningful size" is read when the true coefficient is >= 0.3.
Reads the replicate-level output of 01_rerun_sim.py. No criterion is added; values are reported as they are.
Usage: env/venv/bin/python analysis/posthoc/01_summarize.py   -> 01_false_nonconservation.tsv, 01_summary.tsv, figures/out/FigureS8_readings_by_truth.*"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, 'figures'); import common as F; plt = F.plt
OUT = 'analysis/posthoc'; BINS = [0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.60]; BL = [f'{a:.2f}–{b:.2f}' for a, b in zip(BINS[:-1], BINS[1:])]
SIMS = {'v10': ('40 conditions near the measured values (two-component)', 'sim/results/loo_v10.tsv'), 'v7': ('500 conditions, wide range (two-component)', 'sim/results/loo_final_v7.tsv'), 'one': ('500 conditions, one-component design', 'sim/results/one_v9.tsv')}
Q = {'hm_A': 'Conservation in patients (3 cohorts combined)', 'hm_no18715_A': 'Conservation in patients, without GSE18715', 'ic_A': 'Mitochondrial myopathy vs dystrophy'}
PAR = ['a_sd', 'specific', 'rho', 'conserved', 'pi_h']; long = []; summ = []; binned = {}
for sim, (slab, condfile) in SIMS.items():
    fp = f'{OUT}/01_replicates_{sim}.tsv.gz'
    if not os.path.exists(fp) or f'rerun_{sim}\t' not in open(f'{OUT}/RUNLOG.tsv').read(): print('not finished:', sim); continue   # only completed, checked re-runs
    d = pd.read_csv(fp, sep='\t'); cond = pd.read_csv(condfile, sep='\t', usecols=lambda c: c in ['cond'] + PAR).set_index('cond')
    w = d.pivot(index=['cond', 'rep'], columns='quantity', values='est'); side = w['hm_no18715_A']                      # companion condition of the combined estimate
    for q, qlab in Q.items():
        x = d[d.quantity == q].set_index(['cond', 'rep']); pos = x.lower > 0
        if q == 'hm_A': s = side.reindex(x.index); sup = pos & (s > 0)
        else: sup = pos
        none = ~sup & (x.upper < 0.3) & ~pos if q != 'hm_A' else ~pos & (x.upper < 0.3)      # lower > 0 with a non-positive companion estimate is "inconclusive"
        x = x.assign(supported=sup, no_effect=none, inconclusive=~sup & ~none, supported_small=sup & (x.upper < 0.3), up_lt03=x.upper < 0.3, up_lt0=x.upper < 0, tge=x.truth >= 0.3, bin=pd.cut(x.truth, BINS, right=False, labels=BL))
        # per condition
        for c, g in x.groupby(level='cond'):
            ge = g[g.tge]; r = dict(simulation=sim, quantity=q, level='condition', cond=c, n_replicates=len(g), n_truth_ge_03=len(ge), frac_upper_lt_03_given_truth_ge_03=ge.up_lt03.mean() if len(ge) else np.nan, frac_upper_lt_0_given_truth_ge_03=ge.up_lt0.mean() if len(ge) else np.nan, mean_truth=g.truth.mean(), boot_fail_mean=g.boot_fail.mean())
            r.update(cond.loc[c].to_dict()); long.append(r)
        ge = x[x.tge]; pc = pd.DataFrame([r for r in long if r['simulation'] == sim and r['quantity'] == q]); ok = pc[pc['n_truth_ge_03'] >= 30]
        for metric, col in (('upper < 0.3', 'frac_upper_lt_03_given_truth_ge_03'), ('upper < 0', 'frac_upper_lt_0_given_truth_ge_03')):
            r = dict(simulation=sim, simulation_label=slab, quantity=q, quantity_label=qlab, metric=f'{metric}, given truth >= 0.3', n_replicates_truth_ge_03=len(ge), pooled_fraction=float(ge[{'upper < 0.3': 'up_lt03', 'upper < 0': 'up_lt0'}[metric]].mean()) if len(ge) else np.nan,
                     n_conditions_with_30_or_more=len(ok), max_over_conditions=ok[col].max() if len(ok) else np.nan, median_over_conditions=ok[col].median() if len(ok) else np.nan)
            if len(ok): m = ok.loc[ok[col].idxmax()]; r.update(cond_of_max=int(m.cond), n_of_max=int(m['n_truth_ge_03']), **{f'{p}_of_max': m[p] for p in PAR})
            summ.append(r)
        # binned readings, replicates of all conditions pooled
        b = x.dropna(subset=['bin']).groupby('bin', observed=False).agg(n=('supported', 'size'), supported=('supported', 'mean'), no_effect=('no_effect', 'mean'), inconclusive=('inconclusive', 'mean'), supported_but_small=('supported_small', 'mean'), upper_lt_0=('up_lt0', 'mean')).reset_index(); binned[(sim, q)] = b
        for r in b.itertuples(): long.append(dict(simulation=sim, quantity=q, level='pooled, by bin of the true value', bin=r.bin, n_replicates=r.n, frac_supported=r.supported, frac_no_effect=r.no_effect, frac_inconclusive=r.inconclusive, frac_supported_but_small=r.supported_but_small, frac_upper_lt_0=r.upper_lt_0))
pd.DataFrame(long).to_csv(f'{OUT}/01_false_nonconservation.tsv', sep='\t', index=False, float_format='%.4f'); S = pd.DataFrame(summ); S.to_csv(f'{OUT}/01_summary.tsv', sep='\t', index=False, float_format='%.4f')
# ---- figure: fractions of the three readings by bin of the true value
sims = [s for s in SIMS if (s, 'hm_A') in binned]; fig, axs = plt.subplots(len(sims), 3, figsize=(F.W, 1.9 * len(sims) + 0.9), squeeze=False); fig.subplots_adjust(left=0.08, right=0.99, bottom=0.6 / (1.9 * len(sims) + 0.9), top=1 - 0.75 / (1.9 * len(sims) + 0.9), wspace=0.12, hspace=0.42)
COL = {'supported': F.BLUE, 'inconclusive': F.YELLOW, 'no_effect': F.PURPLE}; LAB = {'supported': 'supported', 'inconclusive': 'inconclusive', 'no_effect': 'no effect of meaningful size'}
for i, sim in enumerate(sims):
    for j, q in enumerate(Q):
        ax = axs[i, j]; b = binned[(sim, q)]; bot = np.zeros(len(b))
        for k in ('supported', 'inconclusive', 'no_effect'): ax.bar(range(len(b)), b[k].fillna(0), bottom=bot, color=COL[k], width=0.82, edgecolor='white', linewidth=0.6, label=LAB[k]); bot += b[k].fillna(0).values
        for xk, (n, ne) in enumerate(zip(b.n, b.no_effect)):
            ax.text(xk, 1.02, f'n={n:,}' if n else 'n=0', ha='center', va='bottom', fontsize=4.2, color=F.INK2)
            if n and ne >= 0.005: ax.text(xk, 1 - ne / 2, f'{ne:.2f}', ha='center', va='center', fontsize=4.6, color='white')
        ax.axvline(3.5, color=F.INK2, lw=0.6, ls='--'); ax.set_ylim(0, 1.12); ax.set_xticks(range(len(b))); ax.set_xticklabels(b.bin, fontsize=4.8); ax.set_yticks([0, 0.5, 1])
        if j: ax.set_yticklabels([])
        else: ax.set_ylabel('Fraction of replicates')
        if i == 0: ax.set_title(Q[q].replace(' (3 cohorts combined)', '\n(3 cohorts combined)').replace(', without', ',\nwithout').replace('myopathy vs', 'myopathy\nvs'), fontsize=6.5)
        if i == len(sims) - 1: ax.set_xlabel('True coefficient (as defined by regression)')
        if j == 0: ax.text(-0.02, 1.2 if i else 1.2, SIMS[sim][0], transform=ax.transAxes, fontsize=6.2, fontweight='bold', va='bottom')
axs[-1, 1].legend(loc='upper center', bbox_to_anchor=(0.5, -0.42), ncol=3, fontsize=5.6)
fig.text(0.012, 0.992, 'POST HOC (SIMULATION)', fontsize=5.5, color='white', va='top', bbox=dict(boxstyle='round,pad=0.25', fc=F.INK2, ec='none'))
F.save(fig, 'FigureS8_readings_by_truth', main=False)
pd.set_option('display.width', 260, 'display.max_columns', 40); print(S.drop(columns=['simulation_label', 'quantity_label']).round(3).to_string(index=False))
for k, b in binned.items(): print(k); print(b.round(3).to_string(index=False))
