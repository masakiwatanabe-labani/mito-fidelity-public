#!/usr/bin/env python3
"""POST HOC items 2-3: figure of the similarity matrix (Pearson; all genes and stress-response core). Reads 02_direct_similarity.tsv.
Usage: env/venv/bin/python analysis/posthoc/02_figure.py -> figures/out/FigureS9_direct_similarity.*"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'figures'); import common as F; plt = F.plt
R = pd.read_csv('analysis/posthoc/02_direct_similarity.tsv', sep='\t'); T = R[(R.block == 'table') & (R.statistic == 'pearson')]
rows = list(dict.fromkeys(T.row)); cols = list(dict.fromkeys(T.column)); SC = [('all genes', 'All analysis genes measured in the cohort'), ('stress-response core (Quiros, 36)', 'Stress-response core (36 genes)')]
fig, axs = plt.subplots(1, 2, figsize=(F.W, 4.6)); fig.subplots_adjust(left=0.215, right=0.955, bottom=0.13, top=0.74, wspace=0.05)
short = lambda c: c.replace(' (TK2, mtDNA deletion)', '').replace(' (TWNK, mtDNA deletion)', '').replace(' (POLG)', '').replace(' (extra)', '').replace('GSE43698 dystrophies', 'GSE43698 dys.').replace(' (DMD)', ' DMD').replace('Myotubes, 3 inhibitors', 'Myotubes').replace('Exercise training', 'Exercise')
for ax, (sc, ttl) in zip(axs, SC):
    M = T[T.scope == sc].pivot(index='row', columns='column', values='value').reindex(index=rows, columns=cols); lo = T[T.scope == sc].pivot(index='row', columns='column', values='lower').reindex(index=rows, columns=cols); hi = T[T.scope == sc].pivot(index='row', columns='column', values='upper').reindex(index=rows, columns=cols)
    star = (lo > 0) | (hi < 0); im = F.heat(ax, M, 0.8, star=star, fs=4.4); ax.set_xticklabels([short(c) for c in cols], rotation=45, ha='left', fontsize=5.2); ax.xaxis.tick_top(); ax.set_yticklabels(rows if ax is axs[0] else [], fontsize=5.6)
    for y in (5.5, 7.5, 10.5): ax.axhline(y, color=F.INK2, lw=0.7)
    for x in (2.5, 4.5, 8.5): ax.axvline(x, color=F.INK2, lw=0.7)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title(ttl, fontsize=7, y=1.22, loc='left')
    for x0, x1, lab in ((0, 2, 'patients'), (3, 4, 'extra'), (5, 8, 'dystrophy'), (9, 10, 'controls')): ax.text((x0 + x1) / 2, len(rows) - 0.2, lab, ha='center', va='top', fontsize=5.2, color=F.INK2)
cax = fig.add_axes([0.215, 0.05, 0.25, 0.014]); cb = fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(-0.8, 0.8), cmap=F.DIV), cax=cax, orientation='horizontal'); cb.ax.tick_params(labelsize=5); cb.outline.set_visible(False)
fig.text(0.49, 0.057, 'Pearson correlation of effects (no regression). * 95% resampling interval excludes 0', fontsize=5.4, va='center')
fig.text(0.012, 0.925, 'Direct similarity between mouse models and human cohorts', fontsize=8, fontweight='bold'); fig.text(0.012, 0.992, 'POST HOC', fontsize=5.5, color='white', va='top', bbox=dict(boxstyle='round,pad=0.25', fc=F.INK2, ec='none'))
F.save(fig, 'FigureS9_direct_similarity', main=False)
