#!/usr/bin/env python3
"""POST HOC item 12 (prereg/POSTHOC_PLAN.md, version 1.4), section 12-7: description of how the processed values of the two series
differ. No reading is attached.
(1) 12e_data_processing.txt: the processing records of the two series matrices, copied as they are, with the range of the values and
    the log2 decision of the main analysis (rule of analysis/p4/01_target_effects.R: 99th percentile > 100, or range > 50 with the
    25th percentile > 0, means not logarithmic; then values <= 0 are set missing and log2 is taken).
(2) 12e_two_series.tsv, part "samples": for the 22 pairs, correlation over probe sets of the processed values (after that log2
    handling) between GSE38417 and GSE109178, and of each with the RMA values of the same array (12c_effects_rma.R).
(3) part "effects": correlation and slope between the gene-level effects (DMD against control) of GSE38417_DMD, GSE109178_DMD and
    GSE109178_DMD_rma over the analysis genes common to the three; part "standard errors": median and quartiles per contrast.
Usage: env/venv/bin/python analysis/posthoc/12e_two_series.py"""
import gzip, io, sys, numpy as np, pandas as pd
from scipy import stats
OUT = 'analysis/posthoc'; HD = 'analysis/p4/heldout'
def series_matrix(g):
    L = gzip.open(f'{HD}/{g}_series_matrix.txt.gz', 'rt', encoding='utf-8', errors='replace').read().split('\n'); b = L.index('!series_matrix_table_begin'); e = L.index('!series_matrix_table_end')
    x = pd.read_csv(io.StringIO('\n'.join(L[b + 1:e])), sep='\t', index_col=0); meta = [l for l in L[:b] if l.startswith('!')]; return x.astype(float), meta
def log2_if_needed(x):
    v = x.values[np.isfinite(x.values)]; q = np.quantile(v, [0, 0.25, 0.5, 0.75, 0.99, 1]); lin = bool(q[4] > 100 or (q[5] - q[0] > 50 and q[1] > 0))
    return (np.log2(x.where(x > 0)) if lin else x), lin, q
P = pd.read_csv(f'{OUT}/12a_pairs.tsv', sep='\t'); P = P[P.kind == 'same name']; assert len(P) == 22 and P.same_array.all()
txt = ['Processing records of the two series, copied from the series matrix files of GEO (analysis/p4/heldout/, retrieved for Phase 4).',
       'The series matrix does not hold a description of the value column; the range of the values is given instead.', '']
X = {}
for g in ('GSE38417', 'GSE109178'):
    x, meta = series_matrix(g); y, lin, q = log2_if_needed(x); X[g] = y
    txt += [f'== {g}', f'probe sets: {len(x)}; samples in the series matrix: {x.shape[1]}', 'quantiles of the values as given (minimum, 25%, 50%, 75%, 99%, maximum): ' + ', '.join(f'{v:.4g}' for v in q),
            f'treated as not logarithmic by the rule of the main analysis, log2 taken: {lin}', 'missing values after that handling: ' + str(int(y.isna().sum().sum()))]
    for key in ('!Sample_data_processing', '!Sample_scan_protocol', '!Sample_hyb_protocol', '!Sample_label_protocol_ch1'):
        for l in [m for m in meta if m.split('\t')[0] == key]:
            vals = [v.strip('"') for v in l.split('\t')[1:]]; c = pd.Series(vals).value_counts()
            for v, n in c.items(): txt.append(f'{key} ({n} of {len(vals)} samples): "{v}"')
    txt.append('')
txt += ['== RMA of this analysis (version C)', 'affy::justRMA with the standard CDF hgu133plus2cdf (background correction, quantile normalisation, median polish; log2 scale), over the 23 arrays of the contrast GSE109178_DMD only (12c_effects_rma.R).', '']
open(f'{OUT}/12e_data_processing.txt', 'w').write('\n'.join(txt))
R = pd.read_csv(f'{OUT}/12_raw/GSE109178_rma23.tsv.gz', sep='\t', index_col=0)
rows = []
def cor(a, b):
    ok = np.isfinite(a.values) & np.isfinite(b.values); return float(np.corrcoef(a.values[ok], b.values[ok])[0, 1]), float(stats.spearmanr(a.values[ok], b.values[ok])[0]), int(ok.sum())
ids = X['GSE38417'].index.intersection(X['GSE109178'].index).intersection(R.index)
for r in P.itertuples():
    a = X['GSE38417'].loc[ids, r.gsm_GSE38417]; b = X['GSE109178'].loc[ids, r.gsm_GSE109178]; c = R.loc[ids, r.gsm_GSE109178]
    for lab, u, v in (('GSE38417 (processed) vs GSE109178 (processed)', a, b), ('GSE38417 (processed) vs RMA', a, c), ('GSE109178 (processed) vs RMA', b, c)):
        pe, sp, n = cor(u, v); rows.append(dict(part='samples', item=r.name_GSE38417, group=r.group_GSE38417, comparison=lab, n=n, pearson=pe, spearman=sp))
S = pd.DataFrame(rows)
for lab, d in S.groupby('comparison', sort=False):
    rows.append(dict(part='samples, summary over the 22 pairs', item='minimum / median / maximum', comparison=lab, n=len(d), pearson=d.pearson.median(), spearman=d.spearman.median(), note=f'Pearson {d.pearson.min():.4f} / {d.pearson.median():.4f} / {d.pearson.max():.4f}; Spearman {d.spearman.min():.4f} / {d.spearman.median():.4f} / {d.spearman.max():.4f}'))
U = pd.read_csv('analysis/p4/real/results/components.tsv', sep='\t').ens
FIT = {'GSE38417_DMD': 'analysis/p4/real/effects/GSE38417_DMD', 'GSE109178_DMD': 'analysis/p4/real/effects/GSE109178_DMD', 'GSE109178_DMD_rma': f'{OUT}/12c_effects/GSE109178_DMD_rma'}
FIT = {k: pd.read_csv(f'{v}/fit.tsv', sep='\t').set_index('ens') for k, v in FIT.items()}; g = pd.Index(U)
for f in FIT.values(): g = g.intersection(f.index)
ks = list(FIT)
for i in range(3):
    for j in range(i + 1, 3):
        x = FIT[ks[i]].effect[g]; y = FIT[ks[j]].effect[g]
        rows.append(dict(part='effects (gene level, DMD vs control)', item=f'{ks[j]} (y) against {ks[i]} (x)', comparison=f'{ks[i]} vs {ks[j]}', n=len(g), pearson=float(np.corrcoef(x, y)[0, 1]), spearman=float(stats.spearmanr(x, y)[0]),
                         slope_y_on_x=float(np.polyfit(x, y, 1)[0]), slope_x_on_y=float(np.polyfit(y, x, 1)[0]), sd_x=float(x.std()), sd_y=float(y.std())))
for k in ks:
    se = FIT[k].se[g]; ef = FIT[k].effect[g]; rows.append(dict(part='standard errors of the effects', item=k, comparison='analysis genes common to the three contrasts', n=len(g), se_q25=float(se.quantile(0.25)), se_median=float(se.median()), se_q75=float(se.quantile(0.75)), sd_effect=float(ef.std()),
                                                              df_median=float(FIT[k].df[g].median()), n_samples=len(pd.read_csv(f"{'analysis/p4/real/effects' if not k.endswith('rma') else OUT + '/12c_effects'}/{k}/X.tsv", sep='\t', comment='#'))))
T = pd.DataFrame(rows); T.to_csv(f'{OUT}/12e_two_series.tsv', sep='\t', index=False, float_format='%.4f')
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 120); print('\n'.join(txt)); print(T[T.part != 'samples'].dropna(axis=1, how='all').to_string(index=False)); print('probe sets compared:', len(ids), '| genes:', len(g))
