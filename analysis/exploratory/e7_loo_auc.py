"""E7 (exploratory; added 2026-12-05, after the Phase 4 decisions).
Concentration (AUC) of the gene sets on the loading c̃ built WITHOUT the Chchd10 group, under the v1.2 grouping
(regrouped mdx). Same AUC definition as analysis/p4/02_phase4.py (section 3c). Also the other three leave-one-group-out
loadings, and bootstrap percentiles (2.5, 97.5) of the AUC over the bootstrap columns of the component.
Run from the repository root:  OMP_NUM_THREADS=6 env/venv/bin/python analysis/exploratory/e7_loo_auc.py"""
import sys, importlib, numpy as np, pandas as pd
from scipy import stats
sys.argv = ['explore', 'real']; sys.path.insert(0, 'analysis/p4'); P4 = importlib.import_module('02_phase4')
L = P4.L; M = P4.model(); U = M.U; ch, vc, nh, vn = M.full(); K = list(P4.GROUPS)
def ctilde(c, n, v): g = (c * n).sum(0) / ((n ** 2).sum(0) - v.sum(0)); return c - g * n
MS = pd.read_csv('analysis/genes/modules.tsv', sep='\t'); MS['ens'] = MS.gene_id.str.split('.').str[0]
def auc(load, m): n = int(m.sum()); return (stats.rankdata(load)[m].mean() - (n + 1) / 2) / (len(load) - n)
comps = {'all four groups': ctilde(ch, nh, vn)}
for k in K: comps[f'without {k}'] = ctilde(L.mean_var([M.GB[j] for j in range(4) if K[j] != k])[0], nh, vn)
rows = []
for name, CT in comps.items():
    for gset, x in MS.groupby('gene_set', sort=False):
        m = np.asarray(U.isin(x.ens)); n = int(m.sum())
        if n < 5: continue
        b = np.array([auc(CT[:, j], m) for j in range(1, CT.shape[1])]); b = b[np.isfinite(b)]
        rows.append({'loading': name, 'gene_set': gset, 'n_in_universe': n, 'auc': auc(CT[:, 0], m), 'boot_2.5': np.percentile(b, 2.5), 'boot_97.5': np.percentile(b, 97.5), 'n_boot': len(b)})
pd.DataFrame(rows).to_csv('analysis/exploratory/results/E7_loo_gene_set_auc.tsv', sep='\t', index=False, float_format='%.4f')
print(pd.DataFrame(rows)[lambda d: d.gene_set.str.startswith('Lin')].to_string(index=False))
