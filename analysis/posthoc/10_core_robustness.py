#!/usr/bin/env python3
"""POST HOC item 10 (prereg/POSTHOC_PLAN.md, version 1.3): robustness of the correlation between the common component
c-hat and the patient effects within the stress-response core.
Cohorts, core genes, c-hat, patient effects, correlation (unweighted Pearson) and resamples (stored boot.npy, 1000) are
those of item 9; no new resampling. Existing code is imported, not rewritten.
Usage: OMP_NUM_THREADS=4 env/venv/bin/python analysis/posthoc/10_core_robustness.py
Output: analysis/posthoc/10_core_robustness.tsv (long format). The reading rule is fixed in the plan (10-3)."""
import sys, os, time, hashlib, numpy as np, pandas as pd
sys.path.insert(0, 'analysis/posthoc'); from lib_ph import *
t0 = time.time()
COH = TARGETS[:3]; assert [c[0] for c in COH] == ['GSE43698_mito', 'GSE129811_0m', 'GSE18715']
def stop(msg): print('STOP:', msg); sys.exit(1)
def pear(x, y):
    dx, dy = x - x.mean(0), y - y.mean(0); return (dx * dy).sum(0) / np.sqrt((dx * dx).sum(0) * (dy * dy).sum(0))
def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()
MITO = [t for k in K for t in P4.GROUPS[k]]; BOOT = {t: f'{L.EFF}/{t}/boot.npy' for t in MITO}; BOOT.update({c[0]: f'{P4.BASE}/effects/{c[0]}/boot.npy' for c in COH})
for t, p in BOOT.items():
    if not os.path.exists(p): stop(f'no stored boot.npy for {t}')
M = P4.model(); U = M.U; ch, vc, nh, vn = M.full(); CORE = U.isin(list(gset('Quirós')))
SYM = MODS[MODS.gene_set.str.startswith('Quirós')].drop_duplicates('ens').set_index('ens').symbol
X = {}; Y = {}; G = {}; XA = {}; YA = {}
for tag, clab, _ in COH:
    d = TC[tag]; meas = U.isin(d.genes); y = d.boot()[d.genes.get_indexer(U[meas])].astype(float); m = CORE[meas]
    X[clab], Y[clab], G[clab] = ch[meas][m], y[m], [SYM[g] for g in U[meas][m]]; XA[clab], YA[clab] = ch[meas], y
    if X[clab].shape[1] != 1 + NB or Y[clab].shape[1] != 1 + NB: stop('number of resamples')
if [len(G[c[1]]) for c in COH] != [36, 33, 36]: stop('numbers of core genes')
# ---- reproduction check against item 9 (r_c, Pearson, core), before anything else is computed
OLD = pd.read_csv(f'{OUT}/09_correlation_differences.tsv', sep='\t', dtype=str); OLD = OLD[(OLD.scope == 'stress-response core') & (OLD.quantity == 'r_c') & (OLD.statistic == 'pearson')].set_index('cohort')
RALL = {}; rep = {}
for _, clab, _ in COH:
    a = pear(X[clab], Y[clab]); RALL[clab] = a; new = ['%.4f' % float(a[0]), '%.4f' % pct(a[1:], 2.5), '%.4f' % pct(a[1:], 97.5)]; old = [OLD.value[clab], OLD.lower[clab], OLD.upper[clab]]
    rep[clab] = dict(old=' '.join(old), new=' '.join(new), identical=old == new)
print('reproduction of r_c (item 9):', rep)
if not all(v['identical'] for v in rep.values()): stop('r_c of item 9 not reproduced')
t_start = time.strftime('%Y-%m-%d %H:%M:%S %Z'); print('item 10 computed from', t_start)
rows = []; bad = []
def add(clab, analysis, k, removed, keep, note, x=None, y=None, stat='pearson r', per_gene=False):
    x = X[clab] if x is None else x; y = Y[clab] if y is None else y
    a = pear(x[keep], y[keep]) if stat == 'pearson r' else np.mean(np.sign(x[keep]) == np.sign(y[keep]), axis=0)
    r = dict(cohort=clab, analysis=analysis, k_removed=k, genes_removed=';'.join(removed), n_genes=int(np.sum(keep)), statistic=stat, value=float(a[0]), selection=note)
    if not per_gene:
        bad.append(float(np.mean(~np.isfinite(a[1:])))); r.update(boot_median=float(np.nanmedian(a[1:])), lower=pct(a[1:], 2.5), upper=pct(a[1:], 97.5), frac_boot_gt0=float(np.mean(a[1:] > 0)) if stat == 'pearson r' else np.nan)
    rows.append(r); return r
READ = {}
for _, clab, _ in COH:
    x, y, g = X[clab], Y[clab], np.array(G[clab]); n = len(g); allk = np.ones(n, bool)
    add(clab, 'all core genes', 0, [], allk, 'none removed')
    # (a) leave one gene out: point estimates for every gene; resamples for the gene whose removal gives the minimum
    loo = [add(clab, '(a) leave-one-out, each gene', 1, [g[i]], np.arange(n) != i, 'every core gene in turn (point estimate only)', per_gene=True)['value'] for i in range(n)]
    imin, imax = int(np.argmin(loo)), int(np.argmax(loo))
    amin = add(clab, '(a) leave-one-out, minimum', 1, [g[imin]], np.arange(n) != imin, 'gene whose removal gives the lowest point estimate (fixed, then resampled)')
    add(clab, '(a) leave-one-out, maximum', 1, [g[imax]], np.arange(n) != imax, 'gene whose removal gives the highest point estimate (fixed, then resampled)')
    # (b) largest |c-hat| (point estimate of c-hat; patient data not used)
    ob = np.argsort(-np.abs(x[:, 0]), kind='stable'); B = {}
    for k in (1, 3, 5):
        keep = allk.copy(); keep[ob[:k]] = False; B[k] = add(clab, '(b) without the largest |c-hat|', k, list(g[ob[:k]]), keep, 'chosen by the point estimate of c-hat; patient data not used')
    # (c) largest |patient effect| of the cohort (chosen with the patient data)
    oc = np.argsort(-np.abs(y[:, 0]), kind='stable')
    for k in (1, 3):
        keep = allk.copy(); keep[oc[:k]] = False; add(clab, '(c) without the largest |patient effect|', k, list(g[oc[:k]]), keep, 'CHOSEN WITH THE PATIENT DATA of this cohort (point estimate of the patient effect)')
    # (d) agreement of direction
    add(clab, '(d) same sign, core genes', 0, [], allk, 'none removed', stat='fraction with the same sign')
    add(clab, '(d) same sign, all analysis genes measured (reference)', 0, [], np.ones(len(XA[clab]), bool), 'none removed', x=XA[clab], y=YA[clab], stat='fraction with the same sign')
    ok = min(loo) > 0 and amin['lower'] > 0 and B[3]['lower'] > 0
    READ[clab] = 'holds without the influential genes' if ok else 'depends on a few genes'
if max(bad) > 0.05: stop(f'not computable in {max(bad):.1%} of resamples')
T = pd.DataFrame(rows); T['reading'] = [READ[c] if a.startswith('all core') else '' for c, a in zip(T.cohort, T.analysis)]
T['used_for_reading'] = T.analysis.map(lambda a: 'yes' if a in ('(a) leave-one-out, each gene', '(a) leave-one-out, minimum') else '')
T.loc[(T.analysis == '(b) without the largest |c-hat|') & (T.k_removed == 3), 'used_for_reading'] = 'yes'
T = T[['cohort', 'analysis', 'k_removed', 'genes_removed', 'n_genes', 'statistic', 'value', 'boot_median', 'lower', 'upper', 'frac_boot_gt0', 'selection', 'used_for_reading', 'reading']]
T.to_csv(f'{OUT}/10_core_robustness.tsv', sep='\t', index=False, float_format='%.4f')
summary = READ[COH[0][1]] if len(set(READ.values())) == 1 else 'no common reading (given per cohort)'
runlog('10', 'core_robustness', resamples=NB, resample_seed='stored boot.npy of the main analysis (seed [20261240, crc32(tag)]); no new resampling', boot_md5={t: md5(p) for t, p in BOOT.items()},
       n_core_genes={c: len(G[c]) for c in G}, reproduction_r_c_item9=rep, max_frac_resamples_not_computable=max(bad), computed_from=t_start, reading=READ, summary=summary, wall_sec=round(time.time() - t0))
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 300); pd.set_option('display.max_colwidth', 40)
print(T[T.analysis != '(a) leave-one-out, each gene'].drop(columns=['selection']).to_string(index=False)); print(T[T.analysis == '(a) leave-one-out, each gene'][['cohort', 'genes_removed', 'value']].to_string(index=False)); print(READ, '| summary:', summary)
