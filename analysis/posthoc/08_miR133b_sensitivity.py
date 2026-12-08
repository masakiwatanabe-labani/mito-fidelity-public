#!/usr/bin/env python3
"""POST HOC item 8-3 (prereg/POSTHOC_PLAN.md version 1.1): the mdx effect of GSE156267 re-estimated with the assigned miR-133b genotype
(08a_effects_miR133b.R): (a) covariate, (b) animals assigned miR-133b wild type only, (c) animals assigned knockout only.
The mdx effect of the main analysis is replaced; the other eight estimation datasets and the target effects are the frozen ones.
Components: lib_components.Model; predictions: P4.predictions (functions of the main analysis, unchanged). Gene set: genes present in all nine datasets.
Usage: OMP_NUM_THREADS=4 env/venv/bin/python analysis/posthoc/08_miR133b_sensitivity.py
Output: analysis/posthoc/08_miR133b_sensitivity.tsv (predictions), 08_miR133b_components.tsv (correlations of effects, components, mouse leave-one-group-out)"""
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, 'analysis/posthoc'); from lib_ph import *
t0 = time.time(); tags = [t for k in K for t in P4.GROUPS[k]] + P4.NONP
VAR = [('main analysis (reproduced)', None), ('(a) miR-133b as covariate', 'GSE156267_mir_covariate'), ('(b) assigned miR-133b wild type only (4 mdx vs 4 wild type)', 'GSE156267_mir_wt_only'), ('(c) assigned miR-133b knockout only (3 mdx vs 4 wild type)', 'GSE156267_mir_ko_only')]
D = {lab: (C[P4.MDX] if t is None else L.DS(f'../posthoc/08_effects/{t}')) for lab, t in VAR}
EN = {'支持': 'supported', '支持。ただし効果は小さい（0.3 未満）': 'supported, effect small', '意味のある大きさの効果はない': 'no effect of meaningful size', '判定できない': 'inconclusive', '成立（下限 > 0）': 'met', '成立（上限 < 0.3）': 'met', '不成立': 'not met', '': ''}
def en(v): return EN.get(v, 'inconclusive (lower > 0 but estimate without GSE18715 not positive)' if str(v).startswith('判定できない（') else v)
PRED = ['2', '2（GSE18715 を除く。併記）', '3', '5', '6', '7']; rel = lambda m, v: 1 - v[:, 0].mean() / (m[:, 0] ** 2).mean()
out = []; comp = []; FRO = pd.read_csv('analysis/p4/real/results/predictions.tsv', sep='\t'); FRO1 = pd.read_csv('analysis/p4/real/results/prediction1_posthoc.tsv', sep='\t'); chk = {}
def cor(a, b):
    g = a.genes.intersection(b.genes); return float(np.corrcoef(a.fit.effect[g], b.fit.effect[g])[0, 1]), len(g)
for lab, t in VAR:
    cache = dict(C); cache[P4.MDX] = D[lab]; U = None
    for x in tags: U = cache[x].genes if U is None else U.intersection(cache[x].genes)
    M = L.Model(P4.GROUPS, P4.NONP, U.sort_values(), cache); ch, vc, nh, vn = M.full(); ct, gam = M.loadings(ch, nh, vn); R, _ = P4.predictions(M, lab); loo = M.loo()
    if t is None:   # reproduction of the frozen results of the main analysis
        d1 = float(np.nanmax(np.abs(R[['estimate', 'lower', 'upper']].values - FRO[['estimate', 'lower', 'upper']].values))); same = bool((R.verdict.fillna('') == FRO.verdict.fillna('')).all())
        d2 = float(np.max(np.abs(np.array([[loo[k]['pi_c'], loo[k]['lo'], loo[k]['hi']] for k in FRO1.group]) - FRO1[['pi_c', 'lower', 'upper']].values)))
        chk = dict(check_predictions_max_abs_diff=d1, check_readings_identical=same, check_mouse_loo_max_abs_diff=d2); print('check against frozen results:', chk, flush=True); assert len(M.U) == 10230 and d1 < 5e-4 and d2 < 5e-4 and same
    r0, n0 = cor(D[lab], C[P4.MDX]); row = dict(variant=lab, n_samples=len(pd.read_csv(f'analysis/effects/{D[lab].tag}/X.tsv', sep='\t', comment='#')), n_genes_mdx_fit=len(D[lab].genes), r_mdx_effect_vs_main=r0, n_genes_r=n0,
                                               r_within_gene_set_vs_main=float(np.corrcoef(D[lab].fit.effect[M.U.intersection(C[P4.MDX].genes)], C[P4.MDX].fit.effect[M.U.intersection(C[P4.MDX].genes)])[0, 1]),
                                               n_genes_model=len(M.U), reliability_c_hat=rel(ch, vc), reliability_n_hat=rel(nh, vn), r_c_hat_n_hat=float(np.corrcoef(ch[:, 0], nh[:, 0])[0, 1]), gamma_hat=float(gam))
    for k, r in loo.items(): row.update({f'loo_{k}': r['pi_c'], f'loo_{k}_lower': r['lo'], f'loo_{k}_upper': r['hi'], f'loo_{k}_boot_fail': r['boot_fail']})
    row['loo_n_lower_gt_0'] = int(sum(r['lo'] > 0 for r in loo.values())); row['loo_max_boot_fail'] = float(max(r['boot_fail'] for r in loo.values())); comp.append(row)
    R = R[R.prediction.isin(PRED)].copy(); R['variant'] = lab; R['n_genes_model'] = len(M.U); R['design'] = R.design.map({'2 成分（主）': 'two-component (main)', '1 成分（感度分析 20）': 'one-component'})
    R['prediction'] = R.prediction.replace({'2（GSE18715 を除く。併記）': '2 without GSE18715'}); R['reading'] = R.verdict.fillna('').map(en); out.append(R[['variant', 'design', 'prediction', 'estimate', 'lower', 'upper', 'boot_fail', 'reading', 'n_genes_model', 'n_genes', 'datasets']])
    print(lab, 'genes', len(M.U), f'{time.time() - t0:.0f} s', flush=True)
R = pd.concat(out); m = R[R.variant == VAR[0][0]].set_index(['design', 'prediction']).reading; R['reading_main'] = [m[(d, p)] for d, p in zip(R.design, R.prediction)]; R['reading_changed'] = R.reading != R.reading_main
R.to_csv(f'{OUT}/08_miR133b_sensitivity.tsv', sep='\t', index=False, float_format='%.4f')
Cm = pd.DataFrame(comp); rbc, nbc = cor(D[VAR[2][0]], D[VAR[3][0]]); Cm['r_b_vs_c'] = rbc; Cm['n_genes_r_b_vs_c'] = nbc; Cm.to_csv(f'{OUT}/08_miR133b_components.tsv', sep='\t', index=False, float_format='%.4f')
mx = float(R[R.variant != VAR[0][0]].boot_fail.max()); mxl = float(Cm[Cm.variant != VAR[0][0]].loo_max_boot_fail.max())
runlog('8', 'miR133b_sensitivity', resamples=NB, resample_seed='[20261240, crc32(tag)] (lib_components.DS.boot)', max_boot_fail_predictions=mx, max_boot_fail_mouse_loo=mxl, n_readings_changed=int(R.reading_changed.sum()), wall_sec=round(time.time() - t0), **chk)
pd.set_option('display.width', 280); pd.set_option('display.max_columns', 60)
print(R[['variant', 'design', 'prediction', 'estimate', 'lower', 'upper', 'boot_fail', 'reading', 'reading_changed']].round(3).to_string(index=False)); print(Cm.round(3).T.to_string()); print('max boot_fail', mx, mxl, 'readings changed', int(R.reading_changed.sum()))
