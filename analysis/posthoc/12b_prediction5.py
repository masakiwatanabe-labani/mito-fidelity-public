#!/usr/bin/env python3
"""POST HOC item 12 (prereg/POSTHOC_PLAN.md, version 1.4), sections 12-5 and 12-6.
The same arrays are held in GSE38417 and GSE109178. Prediction 5 (coefficient of the non-specific injury component, analytical
interval; lib_p4.pooled(fits, 'pn')) and the correlation between the two coefficients across contrasts (E2 of
analysis/exploratory/explore.py) are given with the same arrays counted once:
  version A  GSE6011 and GSE109178 (processed values of GEO; frozen fits)
  version B  GSE6011 and GSE38417  (the same)
  version C  GSE6011 (frozen fit) and GSE109178_DMD_rma (the 23 arrays processed once from the raw data, 12c_effects_rma.R)
Existing code is imported, not rewritten. Stored components and resamples of the main analysis are used; the only new resampling is
that of the new target contrast GSE109178_DMD_rma (lib_p4.TDS.boot, seed [20261240, crc32(tag)], as for every target).
Reproduction checks are done first; the script stops if an existing value is not reproduced.
Usage: OMP_NUM_THREADS=4 env/venv/bin/python analysis/posthoc/12b_prediction5.py
Output: 12b_prediction5.tsv, 12d_contrast_correlations.tsv, a line in RUNLOG.tsv. The reading rule is fixed in the plan (12-8)."""
import sys, time, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, 'analysis/posthoc'); from lib_ph import *
t0 = time.time(); T6, T3, T1 = 'GSE6011_DMD', 'GSE38417_DMD', 'GSE109178_DMD'; TR = 'GSE109178_DMD_rma'
def stop(msg): print('STOP:', msg); sys.exit(1)
f4 = lambda v: f'{v:.4f}'
M = P4.model(); U = M.U; ch, vc, nh, vn = M.full()
F = {t: P.fit_target(TC[t], U, ch, vc, nh, vn) for t in (T6, T3, T1)}
# ---- reproduction check of prediction 5 (first)
FRO = pd.read_csv('analysis/p4/real/results/predictions.tsv', sep='\t'); FRO = FRO[FRO.design == '2 成分（主）']
r3 = P.pooled([F[T6], F[T3], F[T1]], 'pn'); o3 = FRO[FRO.prediction == '5'].iloc[0]; chk = [('three cohorts combined', [o3.estimate, o3.lower, o3.upper], [r3['est'], r3['lower'], r3['upper']], '0.6101 0.3652 0.8549')]
for t, e in ((T6, '0.2601'), (T3, '0.3659'), (T1, '1.2042')):
    o = FRO[(FRO.prediction == '5 の個別') & (FRO.datasets == t)].iloc[0]; r = P.pooled([F[t]], 'pn'); chk.append((t, [o.estimate, o.lower, o.upper], [r['est'], r['lower'], r['upper']], e))
rep5 = {k: dict(frozen=' '.join(f4(v) for v in a), recomputed=' '.join(f4(v) for v in b), value_in_the_plan=e, identical=[f4(v) for v in a] == [f4(v) for v in b] and (' '.join(f4(v) for v in b)).startswith(e.split()[0]) and (len(e.split()) == 1 or ' '.join(f4(v) for v in b) == e)) for k, a, b, e in chk}
print('reproduction of prediction 5:', rep5)
if not all(v['identical'] for v in rep5.values()): stop('prediction 5 of the frozen results is not reproduced')
# ---- reproduction check of the correlations across contrasts (first), from the frozen table of coefficients
E2 = pd.read_csv('analysis/exploratory/results/E2_coefficients.tsv', sep='\t'); CR = pd.read_csv('analysis/exploratory/results/E2_coefficient_correlations.tsv', sep='\t')
INDEP = ~E2.dataset.str.startswith(('Myotubes: p', 'Myotubes: a', 'Myotubes: o'))
SUB = {'all independent contrasts': lambda d: d.indep & np.isfinite(d.pi_c), 'human contrasts only': lambda d: d.dataset.str.startswith('Human') & np.isfinite(d.pi_c),
       'held-out targets only (human, myotubes pooled, exercise)': lambda d: d.indep & ~d.dataset.str.startswith('Mouse') & np.isfinite(d.pi_c)}
def corr(d):
    out = []
    for name, sel in SUB.items():
        x = d[sel(d)]; out.append(dict(subset=name, n=len(x), pearson_pc_pn=float(np.corrcoef(x.pi_c, x.pi_n)[0, 1]), spearman_pc_pn=float(stats.spearmanr(x.pi_c, x.pi_n)[0]), pearson_pc_one=float(np.corrcoef(x.pi_c, x.one_component)[0, 1]), slope_pc_on_pn=float(np.polyfit(x.pi_n, x.pi_c, 1)[0])))
    return pd.DataFrame(out)
E2 = E2.assign(indep=INDEP); c0 = corr(E2); EXPECT = {'all independent contrasts': (26, '-0.744'), 'human contrasts only': (15, '-0.925'), 'held-out targets only (human, myotubes pooled, exercise)': (17, '-0.943')}
repc = {}
for r in c0.itertuples():
    o = CR[CR.subset == r.subset].iloc[0]; cols = ['pearson_pc_pn', 'spearman_pc_pn', 'pearson_pc_one', 'slope_pc_on_pn']
    repc[r.subset] = dict(n=r.n, frozen=' '.join(f'{o[c]:.3f}' for c in cols), recomputed=' '.join(f'{getattr(r, c):.3f}' for c in cols), identical=bool(r.n == o.n == EXPECT[r.subset][0] and f'{r.pearson_pc_pn:.3f}' == EXPECT[r.subset][1] and all(f'{o[c]:.3f}' == f'{getattr(r, c):.3f}' for c in cols)))
print('reproduction of the correlations across contrasts:', repc)
if not all(v['identical'] for v in repc.values()): stop('the correlations of E2 are not reproduced')
# ---- only from here: version C and the versions
t_start = time.strftime('%Y-%m-%d %H:%M:%S %Z'); print('item 12 (12-5, 12-6) computed from', t_start)
DR = P.TDS('analysis/posthoc/12c_effects', TR); FR = P.fit_target(DR, U, ch, vc, nh, vn); F[TR] = FR
rows = []
def add(source, variant, version, tags, r, note='', kind='combined'):
    rows.append(dict(source=source, variant=variant, version=version, kind=kind, datasets=', '.join(tags), estimate=r['est'], lower=r['lower'], upper=r['upper'], se=r['se'], lower_gt_0=bool(r['lower'] > 0), n_genes='/'.join(str(n) for n in r.get('n', [])), note=note))
def pool_stored(es, ses):   # mean of stored coefficients; analytical interval as in lib_p4.pooled(..., 'pn')
    k = len(es); e = float(np.mean(es)); se = float(np.sqrt(np.sum(np.square(ses))) / k); return dict(est=e, lower=e - 1.96 * se, upper=e + 1.96 * se, se=se)
VERS = {'registered (three series; the same arrays counted twice)': [T6, T3, T1], 'A (GSE6011 and GSE109178)': [T6, T1], 'B (GSE6011 and GSE38417)': [T6, T3]}
src = 'main analysis (recomputed from the frozen effects and stored resamples)'
for v, tags in VERS.items(): r = P.pooled([F[t] for t in tags], 'pn'); r['n'] = [F[t]['n_genes'] for t in tags]; add(src, 'main analysis', v, tags, r, 'reproduction check' if v.startswith('registered') else '')
rC = P.pooled([F[T6], FR], 'pn'); rC['n'] = [F[T6]['n_genes'], FR['n_genes']]; add(src, 'main analysis', 'C (GSE6011 and the same arrays processed once from the raw data by RMA)', [T6, TR], rC)
for t in (T6, T3, T1, TR):
    r = P.pooled([F[t]], 'pn'); r['n'] = [F[t]['n_genes']]; add(src, 'main analysis', 'single contrast', [t], r, kind='single: coefficient of the injury component')
    c = P.pooled([F[t]], 'pc'); c['n'] = [F[t]['n_genes']]; add(src, 'main analysis', 'single contrast', [t], c, f"combined interval; fraction of failed resamples {c['boot_fail']:.3f}", kind='single: coefficient of the common component')
reading = 'met also when the same arrays are counted once' if rC['lower'] > 0 else 'not met when the same arrays are counted once'
# ---- variants of the existing tables (versions A and B only; frozen single fits, no refit)
S = pd.read_csv('analysis/p4/real/results/sensitivity_predictions.tsv', sep='\t'); S = S[S.design == '2 成分（主）']; maxd = 0.0
for a in dict.fromkeys(S[S.prediction == '5'].analysis):
    ind = S[(S.analysis == a) & (S.prediction == '5 の個別')].set_index('datasets'); o = S[(S.analysis == a) & (S.prediction == '5')].iloc[0]
    if not all(t in ind.index for t in (T6, T3, T1)): stop(f'single fits missing for {a}')
    for v, tags in VERS.items():
        r = pool_stored([ind.estimate[t] for t in tags], [ind.se[t] for t in tags]); r['n'] = [ind.n_genes[t] for t in tags]
        if v.startswith('registered'): maxd = max(maxd, abs(r['est'] - o.estimate), abs(r['lower'] - o.lower), abs(r['upper'] - o.upper))
        add('analysis/p4/real/results/sensitivity_predictions.tsv (stored single coefficients, four decimals)', a, v, tags, r, 'reproduction check' if v.startswith('registered') else '')
if maxd > 2e-4: stop(f'combined values of the sensitivity table not reproduced from its single rows (max difference {maxd})')
B8 = pd.read_csv(f'{OUT}/08_prediction5_by_cohort.tsv', sep='\t')
for a in dict.fromkeys(B8.variant):
    ind = B8[B8.variant == a].set_index('dataset')
    for v, tags in VERS.items(): r = pool_stored([ind.pi_n[t] for t in tags], [ind.se_n[t] for t in tags]); r['n'] = [ind.n_genes[t] for t in tags]; add('analysis/posthoc/08_prediction5_by_cohort.tsv (stored single coefficients, four decimals)', a, v, tags, r, 'reproduction check' if v.startswith('registered') else '')
# post hoc item 5 (inclusion of genes): the single coefficients are not stored; they are recomputed with the code of that item
# (class Comp of 05_filter_sensitivity.py, executed up to the line before its checks; nothing of that item is written)
code = open(f'{OUT}/05_filter_sensitivity.py').read(); ns = {}; exec(compile(code[:code.index('# ---- check:')], '05_filter_sensitivity.py (definitions)', 'exec'), ns)
O5 = pd.read_csv(f'{OUT}/05_filter_sensitivity.tsv', sep='\t'); O5 = O5[(O5.prediction == '5')].set_index('variant'); maxd5 = 0.0
for label, cache, rule in (('(a) min.count 5', ns['C5'], 'all'), ('(b) relaxed presence rule', C, 'relaxed'), ('(c) both', ns['C5'], 'relaxed')):
    Mv = ns['Comp'](cache, rule); a_, b_, c_, d_ = Mv.full(); Fv = {t: P.fit_target(TC[t], Mv.U, a_, b_, c_, d_) for t in (T6, T3, T1)}
    for v, tags in VERS.items():
        r = P.pooled([Fv[t] for t in tags], 'pn'); r['n'] = [Fv[t]['n_genes'] for t in tags]
        if v.startswith('registered'): o = O5.loc[label]; maxd5 = max(maxd5, abs(r['est'] - o.estimate), abs(r['lower'] - o.lower), abs(r['upper'] - o.upper))
        add('analysis/posthoc/05_filter_sensitivity.tsv (single coefficients recomputed with the code of item 5)', label, v, tags, r, 'reproduction check' if v.startswith('registered') else '')
if maxd5 > 6e-5: stop(f'combined values of item 5 not reproduced (max difference {maxd5})')
T = pd.DataFrame(rows); T['reading'] = ''; T.loc[(T.variant == 'main analysis') & T.version.str.startswith('C '), 'reading'] = reading
T.to_csv(f'{OUT}/12b_prediction5.tsv', sep='\t', index=False, float_format='%.4f')
AB = T[T.version.str.startswith(('A ', 'B ')) & (T.kind == 'combined')].pivot_table(index=['source', 'variant'], columns='version', values='lower', sort=False)
split = AB[(AB.iloc[:, 0] > 0) != (AB.iloc[:, 1] > 0)]; n_var = len(AB)
# ---- correlations across contrasts
lab3, lab1 = 'Human dystrophy: GSE38417 DMD', 'Human dystrophy: GSE109178 DMD'; assert (E2.dataset == lab3).sum() == 1 and (E2.dataset == lab1).sum() == 1
pcR = P.pooled([FR], 'pc'); pnR = P.pooled([FR], 'pn'); p1R = P.pooled([FR], 'p1')
rowR = dict(E2[E2.dataset == lab1].iloc[0]); rowR.update(dataset='Human dystrophy: GSE109178 DMD (RMA, same arrays counted once)', n_genes=FR['n_genes'], pi_c=pcR['est'], pi_c_lo=pcR['lower'], pi_c_hi=pcR['upper'], pi_n=pnR['est'], pi_n_lo=pnR['lower'], pi_n_hi=pnR['upper'], one_component=p1R['est'], one_lo=p1R['lower'], one_hi=p1R['upper'])
VE = {'registered (both rows; reproduction check)': E2, 'A (row of GSE38417 left out)': E2[E2.dataset != lab3], 'B (row of GSE109178 left out)': E2[E2.dataset != lab1],
      'C (the two rows replaced by the one row of GSE109178_DMD_rma)': pd.concat([E2[~E2.dataset.isin([lab3, lab1])], pd.DataFrame([rowR])], ignore_index=True)}
D = pd.concat([corr(d).assign(version=v) for v, d in VE.items()])[['version', 'subset', 'n', 'pearson_pc_pn', 'spearman_pc_pn', 'slope_pc_on_pn', 'pearson_pc_one']]
# name written to the output only (the keys above read the frozen exploratory table and stay as they are there):
# the subset leaves out the three single-inhibitor contrasts, which share a control group
D['subset'] = D.subset.replace({'all independent contrasts': 'all contrasts except the three single-inhibitor contrasts'})
D.to_csv(f'{OUT}/12d_contrast_correlations.tsv', sep='\t', index=False, float_format='%.4f')
runlog('12', 'prediction5_and_contrast_correlations', reproduction_prediction5=rep5, reproduction_correlations=repc, computed_from=t_start, new_target_contrast=TR, target_resampling='lib_p4.TDS.boot, seed [20261240, crc32(tag)], 1000 resamples (the stored components and their resamples are used as they are)',
       version_C=dict(estimate=round(rC['est'], 4), lower=round(rC['lower'], 4), upper=round(rC['upper'], 4)), reading=reading, max_diff_sensitivity_table_from_rounded_single_rows=maxd, max_diff_item5_recomputed=maxd5,
       variants_with_A_and_B=n_var, variants_where_lower_limits_of_A_and_B_differ_in_sign=int(len(split)), wall_sec=round(time.time() - t0))
pd.set_option('display.width', 260); pd.set_option('display.max_colwidth', 70); pd.set_option('display.max_rows', 400)
print(T[T.variant == 'main analysis'].drop(columns=['source', 'variant']).to_string(index=False)); print('reading:', reading)
print('variants with versions A and B:', n_var, '| lower limits of A and B differ in sign in', len(split)); print(AB.round(4).to_string()); print(D.round(4).to_string(index=False)); print('max diff (sensitivity table, from rounded rows):', maxd, '| item 5 recomputed:', maxd5)
