#!/usr/bin/env python3
"""POST HOC item 4 (prereg/POSTHOC_PLAN.md): slope within stress-response gene sets minus slope in the rest of the genes.
Slope: formula of exploratory analysis E1 (weighted regression through the origin of the target effect on the loading c~).
Usage: OMP_NUM_THREADS=4 env/venv/bin/python analysis/posthoc/04_core_vs_rest.py
Output: analysis/posthoc/04_core_vs_rest.tsv"""
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, 'analysis/posthoc'); from lib_ph import *
SEED = 20261208; NPERM = 10000; t0 = time.time(); rng = np.random.default_rng(SEED)
M = P4.model(); U = M.U; ch, vc, nh, vn = M.full(); CT = ctilde(ch, nh, vn)
LOO = {k: L.mean_var([M.GB[j] for j in range(4) if K[j] != k]) for k in K}; CT_LOO = {k: ctilde(LOO[k][0], nh, vn) for k in K}
SIX = [gset('Quirós'), gset('Lin 2024'), gset('OXPHOS'), gset('ミトコンドリア翻訳'), gset('アミノ酸代謝'), gset('一炭素代謝')]; REST = set(U) - set().union(*SIX)   # as in explore.py
SETS = {'Stress-response core (Quiros 2017)': gset('Quirós'), 'ATF4 targets (Reactome R-HSA-380994)': gset('Reactome R-HSA-380994'), 'DELE1-dependent, common to both muscles (Lin 2024)': gset('Lin 2024 共通')}
def load(ds, ctb):
    """Common genes of U and the dataset: y (genes x (1+NB)), w, loading (genes x (1+NB)), mean expression, gene ids."""
    g = U.intersection(ds.genes); i = U.get_indexer(g); j = ds.genes.get_indexer(g); return dict(g=g, y=ds.boot()[j].astype(float), w=1 / ds.fit['var'].values[j], c=ctb[i], ave=ds.fit['AveExpr'].values[j])
def slope(d, m): return (d['w'][m, None] * d['c'][m] * d['y'][m]).sum(0) / (d['w'][m, None] * d['c'][m] ** 2).sum(0)     # the line of explore.py (E1)
def decile(x): return np.minimum((pd.Series(x).rank(method='first').values - 1) * 10 // len(x), 9).astype(int)
def analyse(label, cls, parts):
    """parts: list of dataset dicts (one, or several whose slopes are averaged). Genes: those present in all parts."""
    g = parts[0]['g']
    for p in parts[1:]: g = g.intersection(p['g'])
    sub = []
    for p in parts: k = p['g'].get_indexer(g); sub.append(dict(g=g, y=p['y'][k], w=p['w'][k], c=p['c'][k], ave=p['ave'][k]))
    out = []
    for sname, S in SETS.items():
        ms = g.isin(list(S)); mr = g.isin(list(REST - S)); n = int(ms.sum())
        # slopes on each part's own genes (as in E1), averaged over parts
        sl_s = sum(slope(p, p['g'].isin(list(S))) for p in parts) / len(parts); sl_r = sum(slope(p, p['g'].isin(list(REST - S))) for p in parts) / len(parts); diff = sl_s - sl_r
        # permutation on the common genes: matched on decile of c~ and decile of mean expression
        dc = decile(sub[0]['c'][:, 0]) if len(sub) == 1 else decile(np.mean([p['c'][:, 0] for p in sub], 0)); de = decile(np.mean([pd.Series(p['ave']).rank().values for p in sub], 0))
        A = [p['w'] * p['c'][:, 0] * p['y'][:, 0] for p in sub]; B = [p['w'] * p['c'][:, 0] ** 2 for p in sub]
        obs = float(np.mean([a[ms].sum() / b[ms].sum() for a, b in zip(A, B)])); num = [np.zeros(NPERM) for _ in sub]; den = [np.zeros(NPERM) for _ in sub]; n_fallback = 0
        for c in range(10):
            need = {e: int((ms & (dc == c) & (de == e)).sum()) for e in range(10)}; pool = {e: np.where(mr & (dc == c) & (de == e))[0] for e in range(10)}
            if all(len(pool[e]) >= need[e] for e in range(10)): strata = [(pool[e], need[e]) for e in range(10) if need[e]]
            else: strata = [(np.where(mr & (dc == c))[0], sum(need.values()))]; n_fallback += sum(need.values())     # matched on the c~ decile only
            for idx, r in strata:
                assert len(idx) >= r, (label, sname, c)
                pick = idx[np.argsort(rng.random((NPERM, len(idx))), axis=1)[:, :r]]
                for q in range(len(sub)): num[q] += A[q][pick].sum(1); den[q] += B[q][pick].sum(1)
        null = np.mean([a / b for a, b in zip(num, den)], 0)
        out.append(dict(target=label, target_class=cls, gene_set=sname, n_set=int(np.mean([p['g'].isin(list(S)).sum() for p in parts])), n_rest=int(np.mean([p['g'].isin(list(REST - S)).sum() for p in parts])), slope_set=float(sl_s[0]), slope_set_lo=pct(sl_s[1:], 2.5), slope_set_hi=pct(sl_s[1:], 97.5),
                        slope_rest=float(sl_r[0]), slope_rest_lo=pct(sl_r[1:], 2.5), slope_rest_hi=pct(sl_r[1:], 97.5), difference=float(diff[0]), diff_lo=pct(diff[1:], 2.5), diff_hi=pct(diff[1:], 97.5),
                        perm_n_set_common_genes=n, perm_slope_set_common_genes=obs, perm_null_median=float(np.median(null)), perm_null_lo=pct(null, 2.5), perm_null_hi=pct(null, 97.5), perm_frac_ge_observed=float((null >= obs).mean()), perm_n_matched_on_c_decile_only=n_fallback))
    return out
rows = []; HM = [load(TC[t], CT) for t in ('GSE43698_mito', 'GSE129811_0m', 'GSE18715')]; HL = ['GSE43698 (TK2, mtDNA deletion)', 'GSE129811 (TWNK, mtDNA deletion)', 'GSE18715 (POLG)']
for d, lab in zip(HM, HL): rows += analyse(lab, 'human mitochondrial', [d])
rows += analyse('Mean of the three patient cohorts', 'human mitochondrial', HM)
for k in K: rows += analyse(f'Mouse, leave-one-group-out: {k}', 'control: mouse leave-one-group-out', [load(C[t], CT_LOO[k]) for t in P4.GROUPS[k]])
rows += analyse('Myotubes, 3 inhibitors pooled', 'control: myotubes', [load(TC['GSE132234_3inhibitors'], CT)])
DM = [load(TC[t], CT) for t in ('GSE6011_DMD', 'GSE38417_DMD', 'GSE109178_DMD')]
for d, lab in zip(DM, ('GSE6011 (DMD)', 'GSE38417 (DMD)', 'GSE109178 (DMD)')): rows += analyse(lab, 'control: DMD', [d])
rows += analyse('Mean of the three DMD cohorts', 'control: DMD', DM)
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/04_core_vs_rest.tsv', sep='\t', index=False, float_format='%.4f')
# ---- check against E1 (exploratory): slope in the core and in the rest for the three cohorts
E1 = pd.read_csv('analysis/exploratory/results/E1_gene_set_fits.tsv', sep='\t'); chk = []
for lab, e1 in zip(HL, ('Human mito: GSE43698 (TK2 + mtDNA deletion vs control)', 'Human mito: GSE129811 (0 months)', 'Human mito: GSE18715 (POLG)')):
    a = R[(R.target == lab) & R.gene_set.str.startswith('Stress')].iloc[0]; b = E1[(E1.dataset == e1)].set_index('gene_set').slope; chk.append((lab, a.slope_set, b['ISRmt (Quiros 2017, 59)'], a.slope_rest, b['Rest (in none of the six sets)']))
CK = pd.DataFrame(chk, columns=['target', 'core_here', 'core_E1', 'rest_here', 'rest_E1']); print(CK.round(4).to_string(index=False)); ok = bool((np.abs(CK.core_here - CK.core_E1) < 1e-4).all() and (np.abs(CK.rest_here - CK.rest_E1) < 1e-4).all()); print('agrees with E1:', ok); assert ok
runlog('4', 'core_vs_rest', seed=SEED, permutations=NPERM, resamples=NB, agrees_with_E1=ok, n_rest=len(REST), wall_sec=round(time.time() - t0))
pd.set_option('display.width', 250); print(R[['target', 'gene_set', 'n_set', 'slope_set', 'slope_rest', 'difference', 'diff_lo', 'diff_hi', 'perm_null_median', 'perm_null_hi', 'perm_frac_ge_observed', 'perm_n_matched_on_c_decile_only']].round(3).to_string(index=False))
