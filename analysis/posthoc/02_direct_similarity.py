#!/usr/bin/env python3
"""POST HOC items 2 and 3 (prereg/POSTHOC_PLAN.md): direct similarity of effects without regression; model x cohort table.
Usage: OMP_NUM_THREADS=4 env/venv/bin/python analysis/posthoc/02_direct_similarity.py
Output: analysis/posthoc/02_direct_similarity.tsv (long format). No decision is made."""
import sys, time, numpy as np, pandas as pd
from scipy.stats import rankdata
sys.path.insert(0, 'analysis/posthoc'); from lib_ph import *
t0 = time.time(); M = P4.model(); U = M.U; ch, vc, nh, vn = M.full(); CT = ctilde(ch, nh, vn); ct0 = CT[:, 0]
CORE = U.isin(list(gset('Quirós')))
def scopes(ct_point, measured):
    """Boolean masks over U. Top genes by |c~| are chosen among all analysis genes (fixed), then restricted to measured genes."""
    o = np.argsort(-np.abs(ct_point)); t500 = np.zeros(len(U), bool); t500[o[:500]] = True; t100 = np.zeros(len(U), bool); t100[o[:100]] = True
    return {'all genes': measured, 'top 500 |c~|': measured & t500, 'top 100 |c~|': measured & t100, 'stress-response core (Quiros, 36)': measured & CORE}
def pear(x, y, w=None):
    if w is None: w = np.ones((len(x), 1))
    sw = w.sum(0); mx = (w * x).sum(0) / sw; my = (w * y).sum(0) / sw; dx, dy = x - mx, y - my
    return (w * dx * dy).sum(0) / np.sqrt((w * dx * dx).sum(0) * (w * dy * dy).sum(0))
def stats_for(x, y, v, z=None):
    """x, y: genes x (1 + NB). v: variance of the column dataset (genes). z: n-hat (for the partial correlation)."""
    o = {'pearson': pear(x, y), 'spearman': pear(rankdata(x, axis=0), rankdata(y, axis=0)), 'cosine': (x * y).sum(0) / np.sqrt((x * x).sum(0) * (y * y).sum(0)), 'weighted pearson': pear(x, y, (1 / v)[:, None])}
    if z is not None:
        rxy, rxz, ryz = o['pearson'], pear(x, z), pear(y, z); o['partial pearson given n-hat'] = (rxy - rxz * ryz) / np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))
    return o
rows = []
def put(row, rcls, col, ccls, scope, n, stat, arr, block='table'):
    rows.append(dict(block=block, row=row, row_class=rcls, column=col, column_class=ccls, scope=scope, n_genes=int(n), statistic=stat, value=float(arr[0]), lower=pct(arr[1:], 2.5), upper=pct(arr[1:], 97.5)))
# ---- row vectors on U
MITO = [t for k in K for t in P4.GROUPS[k]]; GRP = {t: k for k in K for t in P4.GROUPS[k]}; X = {t: M.b(t) for t in MITO + P4.NONP}
for tag, clab, ccls in TARGETS:
    d = TC[tag]; meas = U.isin(d.genes); j = d.genes.get_indexer(U[meas]); Y = np.full((len(U), 1 + NB), np.nan); Y[meas] = d.boot()[j].astype(float); V = np.full(len(U), np.nan); V[meas] = d.fit['var'].values[j]
    for scope, m in scopes(ct0, meas).items():
        y, v, z = Y[m], V[m], nh[m]; per = {}
        for t in MITO:
            per[t] = stats_for(X[t][m], y, v, z)
            for s, a in per[t].items(): put(MOUSE_EN[t], f'mouse mitochondrial ({GRP[t]})', clab, ccls, scope, m.sum(), s, a)
        for s in per[MITO[0]]:   # mean of the four groups: datasets averaged within group, then groups averaged
            put('Mean of the four groups', 'mouse mitochondrial, summary', clab, ccls, scope, m.sum(), s, sum(sum(per[t][s] for t in P4.GROUPS[k]) / len(P4.GROUPS[k]) for k in K) / len(K))
        for s, a in stats_for(ch[m], y, v, z).items(): put('Common component c-hat', 'component', clab, ccls, scope, m.sum(), s, a)
        for t in P4.NONP:
            for s, a in stats_for(X[t][m], y, v).items(): put(MOUSE_EN[t], 'mouse non-primary', clab, ccls, scope, m.sum(), s, a)
        for s, a in stats_for(nh[m], y, v).items(): put('Injury component n-hat', 'component', clab, ccls, scope, m.sum(), s, a)
    print(clab, int(meas.sum()), f'{time.time() - t0:.0f} s', flush=True)
# ---- reference (i): each mouse group against c-hat built without it (top genes from the c~ built without it)
allm = np.ones(len(U), bool)
for k in K:
    chk, vck = L.mean_var([M.GB[j] for j in range(len(K)) if K[j] != k]); ctk = ctilde(chk, nh, vn)[:, 0]; g = M.GB[K.index(k)]; vg = sum(M.v(t) for t in P4.GROUPS[k]) / len(P4.GROUPS[k]) ** 2
    for scope, m in scopes(ctk, allm).items():
        for s, a in stats_for(chk[m], g[m], vg[m], nh[m]).items(): put(f'c-hat without {k}', 'component, leave-one-group-out', f'{k} group (mean of its datasets)', 'mouse mitochondrial', scope, m.sum(), s, a, 'reference: mouse with mouse')
# ---- reference (ii): the three patient cohorts with each other
HM = TARGETS[:3]
for a in range(3):
    for b in range(a + 1, 3):
        da, db = TC[HM[a][0]], TC[HM[b][0]]; meas = U.isin(da.genes) & U.isin(db.genes); g = U[meas]; ya = da.boot()[da.genes.get_indexer(g)].astype(float); yb = db.boot()[db.genes.get_indexer(g)].astype(float); vb = db.fit['var'].values[db.genes.get_indexer(g)]
        sc = scopes(ct0, meas)
        for scope, m in sc.items():
            mm = m[meas]
            for s, arr in stats_for(ya[mm], yb[mm], vb[mm]).items(): put(HM[a][1], 'human mitochondrial', HM[b][1], 'human mitochondrial', scope, mm.sum(), s, arr, 'reference: human with human')
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/02_direct_similarity.tsv', sep='\t', index=False, float_format='%.4f')
runlog('2-3', 'direct_similarity', resamples=NB, resample_seed='stored boot.npy of the main analysis (seed [20261240, crc32(tag)])', n_universe=len(U), rows=len(R), wall_sec=round(time.time() - t0))
print(R[(R.statistic == 'pearson') & (R.scope == 'all genes') & (R.block == 'table')].pivot(index='row', columns='column', values='value').round(2).to_string())
