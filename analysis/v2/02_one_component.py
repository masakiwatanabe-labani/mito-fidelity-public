#!/usr/bin/env python3
"""第 9 版: (a) GSE156267 を組み直したうえで 2 成分の設計を回した場合の記録、(b) 1 成分の設計でのマウスの結果（事後解析）。
取り置きのデータは読まない。出力: analysis/v2/results/。使い方: OMP_NUM_THREADS=4 env/venv/bin/python analysis/v2/02_one_component.py"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, 'analysis'); sys.path.insert(0, 'analysis/v2'); import lib_components as L, lib_one as O
OUT = 'analysis/v2/results'; pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.float_format', '{:.3f}'.format)
C = {t: L.DS(t) for t in sorted(os.listdir(L.EFF))}; UT = pd.read_csv('analysis/genes/universe.tsv', sep='\t'); sym = UT.set_index('ens').symbol
G = {'Chchd10': ['GSE273310'], 'Cox10': ['GSE224780'], 'Twinkle': ['GSE199201', 'GSE18119'], 'Polg': ['CRA022003', 'GSE21189']}
def uni(tags):
    u = None
    for t in tags: u = C[t].genes if u is None else u.intersection(C[t].genes)
    return u.sort_values()
mito = sum(G.values(), []); rel = lambda m, v: 1 - v[:, 0].mean() / (m[:, 0] ** 2).mean()
# ---------- (a) 2 成分の設計を、組み直した mdx で回した場合（記録のため。主解析にはしない）
print('=== (a) 2 成分の設計（参考）'); ra = []
for lab, N in (('登録どおりの mdx（第 1.1 版の結果）', ['GSE156267', 'GSE217928', 'GSE330085']), ('組み直した mdx', ['GSE156267_regrouped', 'GSE217928', 'GSE330085']), ('組み直した mdx と除神経の 2 モデル', ['GSE156267_regrouped', 'GSE217928'])):
    U = uni(mito + N); M = L.Model(G, N, U, C); ch, vc, nh, vn = M.full(); r = M.loo()
    nb = np.stack([b[:, 0] for b in M.NB], 1); cc = np.corrcoef(nb.T); row = dict(n_hat=lab, n_genes=len(U), n_hat_reliability=rel(nh, vn), c_hat_reliability=rel(ch, vc), cor_between_non_primary=' '.join(f'{cc[i, j]:.2f}' for i in range(len(N)) for j in range(i)), n_lower_gt_0=sum(x['lo'] > 0 for x in r.values()))
    for k, x in r.items(): row[k] = f"{x['pi_c']:.2f} [{x['lo']:.2f}, {x['hi']:.2f}] 失敗 {x['boot_fail']:.3f}"
    ra.append(row)
RA = pd.DataFrame(ra); RA.to_csv(f'{OUT}/two_component_with_regrouped_mdx.tsv', sep='\t', index=False); print(RA.T.to_string())
# ---------- (b) 1 成分の設計
U = uni(mito); M = O.One(G, U, C); ch, vc = M.full(); print(f'\n=== (b) 1 成分の設計（事後解析）: 遺伝子 {len(U)}（ミトの 4 グループの全データの共通部分）、ĉ の信頼性 {rel(ch, vc):.3f}')
comp = pd.DataFrame(dict(ens=U, symbol=sym.reindex(U).values, c_hat=ch[:, 0], vc=vc[:, 0]))
for k, name in enumerate(M.gn): comp['g_' + name] = M.GB[k][:, 0]
comp.to_csv(f'{OUT}/component_c.tsv', sep='\t', index=False, float_format='%.5f'); print('グループの効果どうしの相関:'); print(comp[[c for c in comp if c.startswith('g_')]].corr().round(2).to_string())
top = comp.sort_values('c_hat', ascending=False); print('ĉ の上位 30:', ', '.join(top.symbol.head(30))); print('ĉ の下位 30:', ', '.join(top.symbol.tail(30)[::-1]))
r = M.loo(); rows = []; drows = []
for k, x in r.items():
    rows.append(dict(group=k, pi=x['pi'], lower=x['lower'], upper=x['upper'], lower_gt_0=x['lower'] > 0, se=x['se'], boot_lo=x['boot_lo'], boot_hi=x['boot_hi'], boot_fail=x['boot_fail']))
    for t, p in x['per_dataset'].items(): drows.append(dict(kind='ミト（1 つ抜き。そのグループを抜いた ĉ）', group=k, dataset=t, **p))
P1 = pd.DataFrame(rows); P1.to_csv(f'{OUT}/prediction1_posthoc.tsv', sep='\t', index=False); print('\n予測 1（事後解析。1 つ抜き）'); print(P1.to_string(index=False)); pis = P1.pi.values
print(f'成立したグループ: {int(P1.lower_gt_0.sum())}／4、係数の平均 {pis.mean():.3f}、SD {pis.std(ddof=1):.3f}')
# 係数の一覧（記述）: 非ミトのモデル、感度分析用のデータ。ĉ は 4 グループ全部（Twinkle の PRJEB73353 だけは Twinkle を抜いた ĉ）
for lab, t in (('mdx（組み直し）', 'GSE156267_regrouped'), ('除神経', 'GSE217928'), ('C26', 'GSE330085'), ('mdx（登録どおり。参考）', 'GSE156267')):
    x = O.apply(C, [t], U, ch, vc); drows.append(dict(kind='非ミト（4 グループ全部の ĉ）', group=lab, dataset=t, **x['per_dataset'][t]))
k = M.gn.index('Twinkle'); chT, vcT = L.mean_var([M.GB[j] for j in range(4) if j != k]); x = O.apply(C, ['PRJEB73353'], U, chT, vcT); drows.append(dict(kind='感度分析用（Twinkle を抜いた ĉ）', group='Twinkle', dataset='PRJEB73353', **x['per_dataset']['PRJEB73353']))
for t in ('GSE198229', 'GSE198229_noANT1'): x = O.apply(C, [t], U, ch, vc); drows.append(dict(kind='感度分析用（4 グループ全部の ĉ）', group='mtDNA 変異系統', dataset=t, **x['per_dataset'][t]))
DT = pd.DataFrame(drows)[['kind', 'group', 'dataset', 'n_genes', 'pi', 'lower', 'upper', 'se', 'boot_fail', 'specific_frac', 'denom_ratio']]; DT.to_csv(f'{OUT}/coefficients_by_dataset.tsv', sep='\t', index=False, float_format='%.4f'); print('\n係数の一覧（データセット単位。記述）'); print(DT.to_string(index=False))
# 感度分析（1 成分。予測 1 の形）
S = [('主（事後解析）', G, {}), ('Chchd10 を外す', {k: v for k, v in G.items() if k != 'Chchd10'}, {}), ('Cox10 を外す', {k: v for k, v in G.items() if k != 'Cox10'}, {}), ('RNA-seq だけ', {'Chchd10': ['GSE273310'], 'Cox10': ['GSE224780'], 'Twinkle': ['GSE199201'], 'Polg': ['CRA022003']}, {}),
     ('GSE21189 を外す', dict(G, Polg=['CRA022003']), {}), ('精度で重みづけた平均', G, dict(weighted=True)), ('PRJEB73353 を Twinkle に入れる', dict(G, Twinkle=['GSE199201', 'GSE18119', 'PRJEB73353']), {}), ('GSE198229 を 5 つめに', dict(G, mtDNA=['GSE198229']), {}),
     ('GSE224780 の 100 万未満の対照 4 本を除く', dict(G, Cox10=['GSE224780_drop_lt1M']), {}), ('第 1.1 版と同じ遺伝子の集合（10,237）', G, dict(universe=pd.Index(sorted(UT[UT.universe].ens))))]
sr = []
for name, g, opt in S:
    u = opt.get('universe', uni(sum(g.values(), []))); m = O.One(g, u, C, weighted=opt.get('weighted', False)); x = m.loo(); row = dict(analysis=name, n_genes=len(u), n_pos=f"{sum(v['lower'] > 0 for v in x.values())}／{len(g)}")
    for k, v in x.items(): row[k] = f"{v['pi']:.2f} [{v['lower']:.2f}, {v['upper']:.2f}]"
    sr.append(row)
SR = pd.DataFrame(sr).fillna(''); SR.to_csv(f'{OUT}/sensitivity_one_component.tsv', sep='\t', index=False); print('\n感度分析（1 成分）'); print(SR.to_string(index=False))
