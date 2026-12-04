#!/usr/bin/env python3
"""EXPLORATORY analyses added AFTER the Phase 4 decisions (instruction document v11, 2026-12-04).
Nothing here changes the confirmatory conclusions (tag phase4-results-v1.2). All outputs go to analysis/exploratory/results/.
Usage: OMP_NUM_THREADS=6 env/venv/bin/python analysis/exploratory/explore.py
E1 gene-set-wise fit of target effects on the loading; E2 both coefficients of the two-component model (plus one-component);
E3 gene-level agreement (top/bottom 100 loadings; 11 indicator genes); E4 per-patient fits; E5 prediction 3 with other age covariates
(effects made by p3_age.R); E6 direction of OXPHOS / mitochondrial-translation gene sets."""
import sys, os, importlib, numpy as np, pandas as pd
from scipy import stats
sys.argv = ['explore', 'real']; sys.path.insert(0, 'analysis/p4'); P4 = importlib.import_module('02_phase4')
L, P, C, TC, T = P4.L, P4.P, P4.C, P4.TC, P4.T
OUT = 'analysis/exploratory/results'; os.makedirs(OUT, exist_ok=True)
M = P4.model(); U = M.U; ch, vc, nh, vn = M.full(); K = list(P4.GROUPS)
def ctilde(c, n, v): g = (c * n).sum(0) / ((n ** 2).sum(0) - v.sum(0)); return c - g * n          # per bootstrap column
CT = ctilde(ch, nh, vn); ct = pd.Series(CT[:, 0], index=U)
LOO = {k: L.mean_var([M.GB[j] for j in range(4) if K[j] != k]) for k in K}                      # (ĉ, vc) without group k
CT_LOO = {k: ctilde(LOO[k][0], nh, vn) for k in K}
MS = pd.read_csv('analysis/genes/modules.tsv', sep='\t'); MS['ens'] = MS.gene_id.str.split('.').str[0]
def gs(prefix): return set(MS[MS.gene_set.str.startswith(prefix)].ens)
SETS = {'ISRmt (Quiros 2017, 59)': gs('Quirós'), 'DELE1-dependent (Lin 2024, union)': gs('Lin 2024'), 'OXPHOS (MitoCarta3.0)': gs('OXPHOS'), 'Mitochondrial translation (MitoCarta3.0)': gs('ミトコンドリア翻訳'),
        'Amino-acid metabolism (Reactome R-HSA-71291)': gs('アミノ酸代謝'), 'One-carbon metabolism (MitoCarta3.0)': gs('一炭素代謝')}
SETS['Rest (in none of the six sets)'] = set(U) - set().union(*SETS.values()); SETS['All genes'] = set(U)
# ---- datasets: (label, class, DS object, loading bootstrap matrix, (ĉ, vc) to use)
D = []
def add(label, cls, ds, ctb=CT, cv=(ch, vc)): D.append(dict(label=label, cls=cls, ds=ds, ct=ctb, cv=cv))
for t, lab in (('GSE43698_mito', 'Human mito: GSE43698 (TK2 + mtDNA deletion vs control)'), ('GSE129811_0m', 'Human mito: GSE129811 (0 months)'), ('GSE18715', 'Human mito: GSE18715 (POLG)')): add(lab, 'human mito (prediction 2)', TC[t])
for t, lab in (('GSE1462', 'Human mito (extra): GSE1462'), ('GSE42986_muscle', 'Human mito (extra): GSE42986 muscle')): add(lab, 'human mito (sensitivity 6)', TC[t])
add('Human internal contrast: GSE43698 mito vs dystrophy', 'human internal contrast (prediction 3)', TC['GSE43698_internal'])
for t, lab in (('GSE43698_dystrophy', 'Human dystrophy: GSE43698 dystrophies vs control'), ('GSE6011_DMD', 'Human dystrophy: GSE6011 DMD'), ('GSE38417_DMD', 'Human dystrophy: GSE38417 DMD'), ('GSE109178_DMD', 'Human dystrophy: GSE109178 DMD')): add(lab, 'human dystrophy', TC[t])
for t, lab in (('GSE115650_FSHD', 'Human non-primary: GSE115650 FSHD'), ('GSE184951_DM1', 'Human non-primary: GSE184951 DM1'), ('GSE201255_CDM', 'Human non-primary: GSE201255 congenital DM'), ('GSE201255_DM1', 'Human non-primary: GSE201255 DM1'), ('GSE202745_LGMD', 'Human non-primary: GSE202745 LGMD-R12')): add(lab, 'human other non-primary', TC[t])
for t, lab in (('GSE132234_3inhibitors', 'Myotubes: 3 inhibitors pooled'), ('GSE132234_piericidin', 'Myotubes: piericidin'), ('GSE132234_antimycin', 'Myotubes: antimycin'), ('GSE132234_oligomycin', 'Myotubes: oligomycin')): add(lab, 'myotubes (prediction 6)', TC[t])
add('Exercise training: GSE221210', 'exercise (prediction 7)', TC['GSE221210_steady'])
for k in K:
    for t in P4.GROUPS[k]: add(f'Mouse mito (leave-one-out): {k} {t}', 'mouse mito, leave-one-out', C[t], CT_LOO[k], LOO[k])
NPE = {P4.MDX: 'mdx (regrouped)', 'GSE217928': 'denervation', 'GSE330085': 'C26 cachexia'}
for t in P4.NONP: add(f'Mouse non-primary: {NPE[t]} {t.split("_")[0]}', 'mouse non-primary (used to build n-hat)', C[t])
INDEP = [d['label'] for d in D if not d['label'].startswith(('Myotubes: p', 'Myotubes: a', 'Myotubes: o'))]
def q(a, p): return float(np.nanpercentile(a, p))
# ================= E1: gene-set-wise fit
rows = []
for d in D:
    g = U.intersection(d['ds'].genes); i = U.get_indexer(g); j = d['ds'].genes.get_indexer(g); y = d['ds'].boot()[j].astype(float); w = 1 / d['ds'].fit['var'].values[j]; c = d['ct'][i]
    for name, S in SETS.items():
        m = g.isin(list(S)); n = int(m.sum())
        if n < 5: continue
        sl = (w[m, None] * c[m] * y[m]).sum(0) / (w[m, None] * c[m] ** 2).sum(0); y0, c0 = y[m, 0], c[m, 0]; nz = (c0 != 0) & (y0 != 0)
        rows.append(dict(dataset=d['label'], cls=d['cls'], gene_set=name, n_genes=n, slope=sl[0], slope_lo=q(sl[1:], 2.5), slope_hi=q(sl[1:], 97.5), sign_agreement=float((np.sign(y0[nz]) == np.sign(c0[nz])).mean()),
                         spearman=float(stats.spearmanr(c0, y0)[0]), median_effect=float(np.median(y0)), mean_loading=float(c0.mean())))
E1 = pd.DataFrame(rows); E1.to_csv(f'{OUT}/E1_gene_set_fits.tsv', sep='\t', index=False, float_format='%.4f')
# ================= E2: both coefficients
rows = []; BOOT = {}
for d in D:
    f = P.fit_target(d['ds'], U, d['cv'][0], d['cv'][1], nh, vn); pc = P.pooled([f], 'pc'); pn = P.pooled([f], 'pn'); p1 = P.pooled([f], 'p1'); ok = np.isfinite(f['pc'][1:]) & np.isfinite(f['pn'][1:]); BOOT[d['label']] = (f['pc'][1:], f['pn'][1:])
    rows.append(dict(dataset=d['label'], cls=d['cls'], n_genes=f['n_genes'], pi_c=pc['est'], pi_c_lo=pc['lower'], pi_c_hi=pc['upper'], pi_n=pn['est'], pi_n_lo=pn['lower'], pi_n_hi=pn['upper'], pi_n_boot_lo=q(np.where(np.isfinite(f['pn'][1:]), f['pn'][1:], -np.inf), 2.5), pi_n_boot_hi=q(np.where(np.isfinite(f['pn'][1:]), f['pn'][1:], np.inf), 97.5),
                     one_component=p1['est'], one_lo=p1['lower'], one_hi=p1['upper'], boot_corr_pc_pn=float(np.corrcoef(f['pc'][1:][ok], f['pn'][1:][ok])[0, 1]) if ok.sum() > 10 else np.nan, boot_fail=float(1 - ok.mean()), specific_frac=f['spec']))
E2 = pd.DataFrame(rows); E2.to_csv(f'{OUT}/E2_coefficients.tsv', sep='\t', index=False, float_format='%.4f')
cr = []
for name, sel in (('all independent contrasts', E2.dataset.isin(INDEP) & np.isfinite(E2.pi_c)), ('human contrasts only', E2.dataset.str.startswith('Human') & np.isfinite(E2.pi_c)), ('held-out targets only (human, myotubes pooled, exercise)', E2.dataset.isin(INDEP) & ~E2.dataset.str.startswith('Mouse') & np.isfinite(E2.pi_c))):
    x = E2[sel]; cr.append(dict(subset=name, n=len(x), pearson_pc_pn=float(np.corrcoef(x.pi_c, x.pi_n)[0, 1]), spearman_pc_pn=float(stats.spearmanr(x.pi_c, x.pi_n)[0]), pearson_pc_one=float(np.corrcoef(x.pi_c, x.one_component)[0, 1]), slope_pc_on_pn=float(np.polyfit(x.pi_n, x.pi_c, 1)[0])))
pd.DataFrame(cr).to_csv(f'{OUT}/E2_coefficient_correlations.tsv', sep='\t', index=False, float_format='%.3f')
comp = dict(rel_c=float(1 - vc[:, 0].mean() / (ch[:, 0] ** 2).mean()), rel_n=float(1 - vn[:, 0].mean() / (nh[:, 0] ** 2).mean()), corr_c_n=float(np.corrcoef(ch[:, 0], nh[:, 0])[0, 1]))
# ================= E3: gene-level agreement
sym = P4.sym; hs = P4.UT.dropna(subset=['human_symbol']).drop_duplicates('ens').set_index('ens').human_symbol; order = ct.sort_values(ascending=False); top = order.index[:100]; bot = order.index[-100:]
HM = ['GSE43698_mito', 'GSE129811_0m', 'GSE18715']; g3 = pd.DataFrame(dict(rank_group=['top100'] * 100 + ['bottom100'] * 100, ens=list(top) + list(bot)))
g3['mouse_symbol'] = g3.ens.map(sym).values; g3['human_symbol'] = g3.ens.map(hs).values; g3['loading_c_tilde'] = g3.ens.map(ct).values
for k in K + list(P4.NONP):   # mouse effects for reference
    pass
for t in HM + ['GSE43698_internal']:
    f = TC[t].fit; g3[f'{t}_log2FC'] = g3.ens.map(f.effect).values; g3[f'{t}_t'] = (g3.ens.map(f.effect) / g3.ens.map(f.se)).values
g3['n_measured_of3'] = g3[[f'{t}_log2FC' for t in HM]].notna().sum(1); sg = np.sign(g3[[f'{t}_log2FC' for t in HM]]).multiply(np.sign(g3.loading_c_tilde), axis=0); g3['n_same_direction_of3'] = (sg > 0).sum(1)
g3.to_csv(f'{OUT}/E3_top_bottom100_genes.tsv', sep='\t', index=False, float_format='%.3f')
s3 = []
for grp, x in g3.groupby('rank_group', sort=False):
    for t in HM + ['GSE43698_internal']:
        e = x[f'{t}_log2FC'].dropna(); tt = x[f'{t}_t'].dropna(); sgn = 1 if grp == 'top100' else -1
        s3.append(dict(rank_group=grp, dataset=t, n_measured=len(e), frac_same_direction=float((np.sign(e) == sgn).mean()), median_log2FC=float(e.median()), frac_same_direction_and_abs_t_gt2=float(((np.sign(e) == sgn) & (tt.abs() > 2)).mean()), frac_opposite_and_abs_t_gt2=float(((np.sign(e) == -sgn) & (tt.abs() > 2)).mean())))
    s3.append(dict(rank_group=grp, dataset='all 3 human mito cohorts', n_measured=int((x.n_measured_of3 == 3).sum()), frac_same_direction=float((x[x.n_measured_of3 == 3].n_same_direction_of3 == 3).mean())))
for t in HM + ['GSE43698_internal']:   # background: all genes
    f = TC[t].fit; g = U.intersection(f.index); s3.append(dict(rank_group='all genes (reference: fraction with positive log2FC)', dataset=t, n_measured=len(g), frac_same_direction=float((f.effect[g] > 0).mean()), median_log2FC=float(f.effect[g].median())))
pd.DataFrame(s3).to_csv(f'{OUT}/E3_top_bottom100_summary.tsv', sep='\t', index=False, float_format='%.3f')
IND = ['Fgf21', 'Gdf15', 'Atf4', 'Atf5', 'Ddit3', 'Asns', 'Psat1', 'Phgdh', 'Mthfd2', 'Shmt2', 'Trib3']; ie = P4.UT[P4.UT.symbol.isin(IND)].drop_duplicates('symbol').set_index('symbol').ens; HUM = [d for d in D if d['label'].startswith('Human')]; ir = []
for d in HUM:
    f = d['ds'].fit
    for gname in IND:
        if ie[gname] in f.index: r = f.loc[ie[gname]]; qq = stats.t.ppf(0.975, r.df); ir.append(dict(dataset=d['label'], gene=gname.upper(), status='tested', log2FC=r.effect, lower=r.effect - qq * r.se, upper=r.effect + qq * r.se))
        else: ir.append(dict(dataset=d['label'], gene=gname.upper(), status='not measured or filtered out'))
I = pd.DataFrame(ir); I.to_csv(f'{OUT}/E3_indicator_genes_human.tsv', sep='\t', index=False, float_format='%.3f')
I['cell'] = [('n/a' if s != 'tested' else f'{e:+.2f}' + ('*' if (lo > 0 or hi < 0) else '')) for s, e, lo, hi in zip(I.status, I.log2FC, I.lower, I.upper)]; IW = I.pivot(index='dataset', columns='gene', values='cell').reindex(index=[d['label'] for d in HUM], columns=[g.upper() for g in IND]); IW.to_csv(f'{OUT}/E3_indicator_genes_human_wide.tsv', sep='\t')
# ================= E4: per-patient fits (patient minus mean of controls; no covariates)
led = pd.read_csv('ledger/samples.tsv', sep='\t', quoting=3).set_index('gsm'); pr = []
def per_patient(tag, dataset):
    d = f'analysis/p4/real/effects/{tag}'; E = pd.read_csv(f'{d}/E.tsv.gz', sep='\t', index_col=0); W = pd.read_csv(f'{d}/W.tsv.gz', sep='\t', index_col=0); X = pd.read_csv(f'{d}/X.tsv', sep='\t', comment='#'); fit = TC[tag].fit
    con = np.array([float(x) for x in open(f'{d}/X.tsv').readline().split(':')[1].split(',')]); Xm = X.drop(columns=['sample', 'strata']).values.astype(float); case = Xm[:, list(con).index(1.0)] == 1; ctrl = ~case
    A = np.einsum('gn,np,nq->gpq', W.values, Xm, Xm); unsc = np.einsum('p,gpq,q->g', con, np.linalg.inv(A), con); s2 = fit['var'].values / unsc   # moderated residual variance per unit weight
    g = U.intersection(E.index); i = U.get_indexer(g); j = E.index.get_indexer(g); wc = W.values[:, ctrl]; mc = (E.values[:, ctrl] * wc).sum(1) / wc.sum(1)
    for k in np.where(case)[0]:
        y = E.values[:, k] - mc; v = s2 * (1 / W.values[:, k] + 1 / wc.sum(1)); pc, pn, s1, s2_, sp = L.coef(y[j, None], v[j], ch[i][:, :1], nh[i][:, :1], vc[i][:, :1], vn[i][:, :1], se=True); gsm = X['sample'][k]
        ii = {gname.upper(): float(y[E.index.get_loc(ie[gname])]) if ie[gname] in E.index else np.nan for gname in ('Gdf15', 'Fgf21', 'Trib3', 'Atf5')}
        pr.append(dict(dataset=dataset, sample=gsm, group=led.group.get(gsm, ''), sex_registered=led.sex.get(gsm, ''), age_registered=led.age.get(gsm, ''), n_controls=int(ctrl.sum()), pi_c=float(pc[0]), pi_c_lo=float(pc[0] - 1.96 * s1), pi_c_hi=float(pc[0] + 1.96 * s1), pi_n=float(pn[0]), pi_n_lo=float(pn[0] - 1.96 * s2_), pi_n_hi=float(pn[0] + 1.96 * s2_), **{f'log2diff_{a}': b for a, b in ii.items()}))
per_patient('GSE43698_mito', 'GSE43698 mito'); per_patient('GSE43698_dystrophy', 'GSE43698 dystrophy'); per_patient('GSE129811_0m', 'GSE129811'); per_patient('GSE18715', 'GSE18715')
E4 = pd.DataFrame(pr); sc = pd.read_csv('analysis/p4/real/qc/GSE43698_sex_call.tsv', sep='\t').set_index('gsm'); E4['sex_from_expression'] = E4['sample'].map(sc.sex_expr); E4.to_csv(f'{OUT}/E4_per_patient.tsv', sep='\t', index=False, float_format='%.3f')
# ================= E5: prediction 3 with other age covariates (post hoc sensitivity; effects from p3_age.R)
ED = 'analysis/exploratory/effects'; e5 = []
main = P.pooled([P.fit_target(TC['GSE43698_internal'], U, ch, vc, nh, vn)], 'pc'); e5.append(dict(analysis='main (registered): GEO age + sex from expression', **{k: main[k] for k in ('est', 'lower', 'upper')}, reading=P.read_rule(main)))
for tag, lab in (('GSE43698_internal_biopsyage', 'post hoc: age at biopsy from Kalko 2014 Table 1 for the 8 mito patients (others: GEO age) + sex'), ('GSE43698_internal_noage', 'post hoc: no age covariate (sex only)'), ('GSE43698_internal_noage_nosex', 'post hoc: no covariates')):
    if os.path.exists(f'{ED}/{tag}/fit.tsv'): f = P.fit_target(P.TDS(ED, tag), U, ch, vc, nh, vn); r = P.pooled([f], 'pc'); o = P.pooled([f], 'p1'); e5.append(dict(analysis=lab, **{k: r[k] for k in ('est', 'lower', 'upper')}, reading=P.read_rule(r), pi_n=float(f['pn'][0]), one_component=o['est'], one_lo=o['lower'], one_hi=o['upper']))
E5 = pd.DataFrame(e5); E5.to_csv(f'{OUT}/E5_prediction3_age.tsv', sep='\t', index=False, float_format='%.4f')
# ================= E6: direction of OXPHOS and mitochondrial-translation gene sets
rows = []; extra = [(f'Mouse (sensitivity only): PRJEB73353 Twinkle', C['PRJEB73353'])]
for label, ds in [(d['label'], d['ds']) for d in D] + extra:
    b = None
    for name in ('OXPHOS (MitoCarta3.0)', 'Mitochondrial translation (MitoCarta3.0)', 'ISRmt (Quiros 2017, 59)', 'All genes'):
        S = SETS[name] if name != 'All genes' else set(ds.genes); m = ds.genes.isin(list(S)); n = int(m.sum())
        if n < 5: continue
        if b is None: b = ds.boot()
        md = np.median(b[m], axis=0); f = ds.fit[m]; rows.append(dict(dataset=label, gene_set=name, n_genes=n, median_log2FC=float(md[0]), lo=q(md[1:], 2.5), hi=q(md[1:], 97.5), frac_down=float((f.effect < 0).mean()), frac_down_abs_t_gt2=float(((f.effect / f.se) < -2).mean()), frac_up_abs_t_gt2=float(((f.effect / f.se) > 2).mean())))
E6 = pd.DataFrame(rows); E6.to_csv(f'{OUT}/E6_oxphos_direction.tsv', sep='\t', index=False, float_format='%.4f')
import json; json.dump(dict(n_genes=len(U), components=comp, sets={k: int(U.isin(list(v)).sum()) for k, v in SETS.items()}), open(f'{OUT}/summary.json', 'w'), indent=1)
pd.set_option('display.width', 260, 'display.max_columns', 40, 'display.max_rows', 400, 'display.max_colwidth', 70, 'display.float_format', '{:.2f}'.format)
print('== sets in universe', {k: int(U.isin(list(v)).sum()) for k, v in SETS.items()}); print(comp)
print('\n== E1 slope'); print(E1.pivot(index='dataset', columns='gene_set', values='slope').reindex(index=[d['label'] for d in D], columns=list(SETS)).to_string())
print('\n== E1 sign agreement'); print(E1.pivot(index='dataset', columns='gene_set', values='sign_agreement').reindex(index=[d['label'] for d in D], columns=list(SETS)).to_string())
print('\n== E2'); print(E2.drop(columns=['cls']).to_string(index=False)); print(pd.DataFrame(cr).to_string(index=False))
print('\n== E3'); print(pd.DataFrame(s3).to_string(index=False)); print(IW.to_string())
print('\n== E4'); print(E4.to_string(index=False))
print('\n== E5'); print(E5.to_string(index=False))
print('\n== E6'); print(E6.pivot(index='dataset', columns='gene_set', values='median_log2FC').to_string())
