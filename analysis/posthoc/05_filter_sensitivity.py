#!/usr/bin/env python3
"""POST HOC item 5 (prereg/POSTHOC_PLAN.md): sensitivity of the five predictions to the inclusion of genes.
(a) effects of the 7 mouse RNA-seq estimation datasets re-made with filterByExpr min.count = 5 (05a_effects_mincount.R);
(b) genes present in >= 3 of 4 mitochondrial groups and >= 2 of 3 injury models; (c) both.
Coefficients, intervals and readings come from the functions of the main analysis (P4.predictions -> lib_p4.fit_target, pooled, read_rule).
Usage: OMP_NUM_THREADS=4 env/venv/bin/python analysis/posthoc/05_filter_sensitivity.py
Output: analysis/posthoc/05_filter_sensitivity.tsv, 05_indicator_gene_status.tsv"""
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, 'analysis/posthoc'); from lib_ph import *
t0 = time.time(); RNASEQ = ['GSE273310', 'GSE224780', 'GSE199201', 'CRA022003', P4.MDX, 'GSE217928', 'GSE330085']
C5 = dict(C); C5.update({t: L.DS(f'../posthoc/05_effects_mc5/{t}') for t in RNASEQ})          # resamples: L.DS.boot(), seed [20261240, crc32(tag)]
class Comp:
    """Components with missing values allowed. rule 'all': gene in every dataset (main analysis). rule 'relaxed': gene in >= 3 of 4
    mitochondrial groups (in >= 1 dataset of the group) and in >= 2 of 3 injury models."""
    def __init__(self, cache, rule):
        tags = [t for k in K for t in P4.GROUPS[k]] + P4.NONP; allg = cache[tags[0]].genes
        for t in tags[1:]: allg = allg.union(cache[t].genes)
        def arr(t): d = cache[t]; a = np.full((len(allg), 1 + NB), np.nan); a[allg.get_indexer(d.genes)] = d.boot(); return a
        GB = [np.nanmean(np.stack([arr(t) for t in P4.GROUPS[k]]), 0) if len(P4.GROUPS[k]) > 1 else arr(P4.GROUPS[k][0]) for k in K]; NBm = [arr(t) for t in P4.NONP]
        every = np.all([allg.isin(cache[t].genes) for t in tags], 0); pg = np.stack([np.isfinite(g[:, 0]) for g in GB]); pn = np.stack([np.isfinite(g[:, 0]) for g in NBm])
        keep = every if rule == 'all' else (pg.sum(0) >= 3) & (pn.sum(0) >= 2)
        if rule == 'all':   # group mean requires every dataset of the group, as in the main analysis
            GB = [sum(arr(t) for t in P4.GROUPS[k]) / len(P4.GROUPS[k]) for k in K]
        o = np.argsort(allg[keep]); self.U = allg[keep][o]; self.GB = [g[keep][o] for g in GB]; self.NB = [g[keep][o] for g in NBm]
        self.n_groups_present = np.stack([np.isfinite(g[:, 0]) for g in self.GB]).sum(0); self.n_models_present = np.stack([np.isfinite(g[:, 0]) for g in self.NB]).sum(0)
    @staticmethod
    def mean_var(arrs):
        """L.mean_var extended to missing values: slope of each group on the mean over the genes it has; per gene, sum of squared residuals / (k - 1) / k."""
        A = np.stack(arrs); ok = np.isfinite(A); k = ok.sum(0); m = np.nansum(A, 0) / k; ss = np.zeros_like(m)
        for a, p in zip(arrs, ok):
            a0 = np.where(p, a, 0.0); m0 = np.where(p, m, 0.0); s = (a0 * m0).sum(0) / (m0 * m0).sum(0); ss += np.where(p, (a0 - s * m0) ** 2, 0.0)
        return m, ss / (k - 1) / k
    def full(self): ch, vc = self.mean_var(self.GB); nh, vn = self.mean_var(self.NB); return ch, vc, nh, vn
# ---- check: the code of this item on the effects and gene set of the main analysis must reproduce the frozen predictions.tsv
FRO = pd.read_csv('analysis/p4/real/results/predictions.tsv', sep='\t'); M0 = Comp(C, 'all'); R0, _ = P4.predictions(M0, 'check')
assert len(M0.U) == 10230 and len(R0) == len(FRO); dmax = float(np.nanmax(np.abs(R0[['estimate', 'lower', 'upper']].values - FRO[['estimate', 'lower', 'upper']].values))); same_v = bool((R0.verdict.fillna('') == FRO.verdict.fillna('')).all())
print(f'check against frozen predictions.tsv: max abs difference {dmax:.2e}, readings identical: {same_v}', flush=True); assert dmax < 5e-4 and same_v
# ---- variants
EN = {'支持': 'supported', '支持。ただし効果は小さい（0.3 未満）': 'supported, effect small', '意味のある大きさの効果はない': 'no effect of meaningful size', '判定できない': 'inconclusive', '成立（下限 > 0）': 'met', '成立（上限 < 0.3）': 'met', '不成立': 'not met', '': ''}
def en(v): return EN.get(v, 'inconclusive (lower > 0 but estimate without GSE18715 not positive)' if str(v).startswith('判定できない（') else v)
IND = ['Fgf21', 'Gdf15', 'Atf4', 'Atf5', 'Ddit3', 'Asns', 'Psat1', 'Phgdh', 'Mthfd2', 'Shmt2', 'Trib3']; ie = P4.UT[P4.UT.symbol.isin(IND)].drop_duplicates('symbol').set_index('symbol').ens.reindex(IND)
out = []; INU = {}; NG = {}
def keep(label, R, M):
    R = R[R.prediction.isin(['2', '2（GSE18715 を除く。併記）', '3', '5', '6', '7'])].copy(); R['variant'] = label; R['n_genes_model'] = len(M.U); R['n_indicator_genes_in_model'] = int(ie.isin(M.U).sum())
    R['design'] = R.design.map({'2 成分（主）': 'two-component (main)', '1 成分（感度分析 20）': 'one-component'}); R['prediction'] = R.prediction.replace({'2（GSE18715 を除く。併記）': '2 without GSE18715'}); R['reading'] = R.verdict.map(en)
    out.append(R[['variant', 'design', 'prediction', 'estimate', 'lower', 'upper', 'boot_fail', 'reading', 'n_genes_model', 'n_indicator_genes_in_model', 'n_genes', 'datasets']]); INU[label] = ie.isin(M.U).values; NG[label] = M
keep('main analysis (reproduced)', R0, M0)
for label, cache, rule in (('(a) min.count 5', C5, 'all'), ('(b) relaxed presence rule', C, 'relaxed'), ('(c) both', C5, 'relaxed')):
    M = Comp(cache, rule); R, _ = P4.predictions(M, label); keep(label, R, M)
    print(label, 'genes', len(M.U), 'by groups present', dict(zip(*np.unique(M.n_groups_present, return_counts=True))), 'by models present', dict(zip(*np.unique(M.n_models_present, return_counts=True))), f'{time.time() - t0:.0f} s', flush=True)
# registered sensitivity analysis 16, alongside
S = pd.read_csv('analysis/p4/real/results/sensitivity_predictions.tsv', sep='\t'); s16 = S[S.analysis.str.startswith('16 ')]; s16 = s16[s16.prediction.isin(['2', '2（GSE18715 を除く。併記）', '3', '5', '6', '7'])].copy()
s16['variant'] = 'registered sensitivity analysis 16 (GSE224780 genes by the earlier criterion; frozen result)'; s16['design'] = s16.design.map({'2 成分（主）': 'two-component (main)', '1 成分（感度分析 20）': 'one-component'}); s16['prediction'] = s16.prediction.replace({'2（GSE18715 を除く。併記）': '2 without GSE18715'}); s16['reading'] = s16.verdict.fillna('').map(en)
s16['n_genes_model'] = s16.n_genes_model if 'n_genes_model' in s16 else np.nan; s16['n_indicator_genes_in_model'] = np.nan
out.append(s16[['variant', 'design', 'prediction', 'estimate', 'lower', 'upper', 'boot_fail', 'reading', 'n_genes_model', 'n_indicator_genes_in_model', 'n_genes', 'datasets']])
R = pd.concat(out); R.to_csv(f'{OUT}/05_filter_sensitivity.tsv', sep='\t', index=False, float_format='%.4f')
# ---- present state of the 11 indicator genes
rows = []; tags = [t for k in K for t in P4.GROUPS[k]] + P4.NONP; IG = pd.read_csv('analysis/p4/real/results/indicator_genes.tsv', sep='\t')
for g in IND:
    r = dict(gene=g, ens=ie[g])
    for t in tags: r[f'{t} (main)'] = bool(ie[g] in C[t].genes)
    for t in RNASEQ: r[f'{t} (min.count 5)'] = bool(ie[g] in C5[t].genes)
    for lab in INU: r[f'in gene set: {lab}'] = bool(INU[lab][IND.index(g)])
    for t in sorted(set(IG.dataset) - set(tags) - {'GSE156267_regrouped'}):
        x = IG[(IG.dataset == t) & (IG.gene == g)]; r[f'target {t}'] = bool(x.passed.iloc[0]) if len(x) else False
    rows.append(r)
pd.DataFrame(rows).to_csv(f'{OUT}/05_indicator_gene_status.tsv', sep='\t', index=False)
mx = float(R[~R.variant.str.startswith('registered')].boot_fail.max()); runlog('5', 'filter_sensitivity', resamples=NB, resample_seed='[20261240, crc32(tag)] (lib_components.DS.boot)', check_max_abs_diff=dmax, check_readings_identical=same_v, max_boot_fail=mx, wall_sec=round(time.time() - t0))
pd.set_option('display.width', 250); print(R[R.prediction.isin(['2', '3', '5', '6', '7'])][['variant', 'design', 'prediction', 'estimate', 'lower', 'upper', 'boot_fail', 'reading', 'n_genes_model', 'n_indicator_genes_in_model']].round(3).to_string(index=False)); print('max boot_fail', mx)
