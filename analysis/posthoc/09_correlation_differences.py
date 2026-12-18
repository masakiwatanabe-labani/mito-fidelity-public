#!/usr/bin/env python3
"""POST HOC item 9 (prereg/POSTHOC_PLAN.md, version 1.2): differences between correlations.
Patient effect against (1) common component c-hat, (2) mdx effect, (3) injury component n-hat; d1 = r1 - r2, d2 = r1 - r3.
Uses the stored boot.npy of the main analysis; no new resampling. Existing code is imported, not rewritten.
Usage: OMP_NUM_THREADS=4 env/venv/bin/python analysis/posthoc/09_correlation_differences.py
Output: analysis/posthoc/09_correlation_differences.tsv (long format). The reading rule is fixed in the plan (9-4)."""
import sys, os, time, hashlib, numpy as np, pandas as pd
from scipy.stats import rankdata
sys.path.insert(0, 'analysis/posthoc'); from lib_ph import *
t0 = time.time()
COH = TARGETS[:3]; assert [c[0] for c in COH] == ['GSE43698_mito', 'GSE129811_0m', 'GSE18715']
EXPECT = {'stress-response core': [36, 33, 36], 'all genes': [9405, 9195, 9354]}
OLD_SCOPE = {'stress-response core': 'stress-response core (Quiros, 36)', 'all genes': 'all genes'}
OLD_ROW = {'r_c': 'Common component c-hat', 'r_mdx': MOUSE_EN[P4.MDX], 'r_nhat': 'Injury component n-hat'}
def stop(msg): print('STOP:', msg); sys.exit(1)
def pear(x, y):
    dx, dy = x - x.mean(0), y - y.mean(0); return (dx * dy).sum(0) / np.sqrt((dx * dx).sum(0) * (dy * dy).sum(0))
def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()
# ---- stored resamples only (boot() would resample if the file were missing)
MITO = [t for k in K for t in P4.GROUPS[k]]; BOOT = {t: f'{L.EFF}/{t}/boot.npy' for t in MITO + P4.NONP}; BOOT.update({c[0]: f'{P4.BASE}/effects/{c[0]}/boot.npy' for c in COH})
for t, p in BOOT.items():
    if not os.path.exists(p): stop(f'no stored boot.npy for {t}')
M = P4.model(); U = M.U; ch, vc, nh, vn = M.full(); mdx = M.b(P4.MDX); CORE = U.isin(list(gset('Quirós')))
# ---- (2) and (3) use the same resample of mdx: n-hat is the mean of the non-primary effects of the same column, and its mdx member is the array used for (2)
j = P4.NONP.index(P4.MDX); same_array = bool(np.array_equal(M.NB[j], mdx)); nh_is_mean = float(np.abs(nh - sum(M.NB) / len(M.NB)).max()); ch_is_mean = float(np.abs(ch - sum(M.GB) / len(M.GB)).max())
if not same_array or nh_is_mean > 0 or ch_is_mean > 0: stop('n-hat / c-hat are not the column-wise means expected')
ncol = {t: int(np.load(p, mmap_mode='r').shape[1]) for t, p in BOOT.items()}
if set(ncol.values()) != {1 + NB}: stop(f'numbers of resamples differ: {ncol}')
# ---- correlations (point estimate in column 0, resamples in columns 1..NB)
R = {}; NG = {}
for tag, clab, _ in COH:
    d = TC[tag]; meas = U.isin(d.genes); Y = d.boot()[d.genes.get_indexer(U[meas])].astype(float)
    for scope, m in (('stress-response core', CORE[meas]), ('all genes', np.ones(int(meas.sum()), bool))):
        y = Y[m]; x = {'r_c': ch[meas][m], 'r_mdx': mdx[meas][m], 'r_nhat': nh[meas][m]}; NG[scope, clab] = int(m.sum())
        for q, a in x.items():
            R[scope, clab, q, 'pearson'] = pear(a, y); R[scope, clab, q, 'spearman'] = pear(rankdata(a, axis=0), rankdata(y, axis=0))
for scope, exp in EXPECT.items():
    got = [NG[scope, c[1]] for c in COH]
    if got != exp: stop(f'numbers of genes {scope}: {got}, expected {exp}')
bad = max(float(np.mean(~np.isfinite(a[1:]))) for a in R.values())
if bad > 0.05: stop(f'correlation not computable in {bad:.1%} of resamples')
# ---- check of reproduction against 02_direct_similarity.tsv, before any difference is computed
OLD = pd.read_csv(f'{OUT}/02_direct_similarity.tsv', sep='\t', dtype=str); OLD = OLD[OLD.block == 'table']; rep = []
for (scope, clab, q, s), a in R.items():
    o = OLD[(OLD.row == OLD_ROW[q]) & (OLD.column == clab) & (OLD.scope == OLD_SCOPE[scope]) & (OLD.statistic == s)]; assert len(o) == 1, (scope, clab, q, s)
    o = o.iloc[0]; new = ['%.4f' % float(a[0]), '%.4f' % pct(a[1:], 2.5), '%.4f' % pct(a[1:], 97.5)]; old = [o.value, o.lower, o.upper]
    rep.append(dict(scope=scope, cohort=clab, quantity=q, statistic=s, n_genes_old=o.n_genes, n_genes_new=NG[scope, clab], old=' '.join(old), new=' '.join(new), identical=(old == new and int(o.n_genes) == NG[scope, clab])))
rep = pd.DataFrame(rep); rep.to_csv(f'{OUT}/09_reproduction_check.tsv', sep='\t', index=False)
npe = rep[rep.statistic == 'pearson']; print(f'reproduction (pearson): {int(npe.identical.sum())} of {len(npe)} rows identical; spearman: {int(rep[rep.statistic == "spearman"].identical.sum())} of {len(rep) - len(npe)}')
if not npe.identical.all(): print(npe[~npe.identical].to_string()); stop('existing table not reproduced')
# ---- differences (only from here)
t_diff = time.strftime('%Y-%m-%d %H:%M:%S %Z'); print('differences computed from', t_diff)
def reading(v, lo, hi, other):
    if lo > 0 and v > 0: return 'common component closer'
    if hi < 0 and v < 0: return f'{other} closer'
    return 'withheld'
rows = []
for scope in EXPECT:
    for tag, clab, _ in COH:
        for s in ('pearson', 'spearman'):
            r = {q: R[scope, clab, q, s] for q in OLD_ROW}; r['d_c_minus_mdx'] = r['r_c'] - r['r_mdx']; r['d_c_minus_nhat'] = r['r_c'] - r['r_nhat']
            for q, a in r.items():
                v, lo, hi = float(a[0]), pct(a[1:], 2.5), pct(a[1:], 97.5); isd = q.startswith('d_')
                rd = reading(v, lo, hi, 'mdx' if q == 'd_c_minus_mdx' else 'injury component') if isd and s == 'pearson' else ('not used for the reading' if isd else '')
                rows.append(dict(scope=scope, n_genes=NG[scope, clab], cohort=clab, quantity=q, statistic=s, value=v, boot_median=float(np.nanmedian(a[1:])), lower=lo, upper=hi, frac_boot_gt0=float(np.mean(a[1:] > 0)), reading=rd))
T = pd.DataFrame(rows); T.to_csv(f'{OUT}/09_correlation_differences.tsv', sep='\t', index=False, float_format='%.4f')
D = T[T.quantity.str.startswith('d_') & (T.statistic == 'pearson')]
summ = {f'{sc} | {q}': (g.reading.iloc[0] if g.reading.nunique() == 1 and g.reading.iloc[0] != 'withheld' else 'withheld') for (sc, q), g in D.groupby(['scope', 'quantity'], sort=False)}
runlog('9', 'correlation_differences', resamples=NB, resample_seed='stored boot.npy of the main analysis (seed [20261240, crc32(tag)]); no new resampling', boot_md5={t: md5(p) for t, p in BOOT.items()},
       n_genes={f'{sc} | {c}': n for (sc, c), n in NG.items()}, reproduction_pearson_rows_identical=f'{int(npe.identical.sum())}/{len(npe)}', reproduction_spearman_rows_identical=f'{int(rep[rep.statistic == "spearman"].identical.sum())}/{len(rep) - len(npe)}',
       mdx_array_in_nhat_is_array_of_r_mdx=same_array, max_abs_nhat_minus_columnwise_mean=nh_is_mean, max_frac_resamples_not_computable=bad, differences_started=t_diff, summary=summ, wall_sec=round(time.time() - t0))
pd.set_option('display.width', 250); print(T.to_string(index=False)); print(summ)
