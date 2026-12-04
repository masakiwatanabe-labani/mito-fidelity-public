#!/usr/bin/env python3
"""Phase 3: 2 成分の推定（全グループの版と 1 つ抜きの版）、予測 1 の判定、マウスだけで済む副次解析と感度分析。事前登録 第 1.1 版。
取り置きのデータ（ヒト、GSE132234、GSE221210）は読まない。出力: analysis/results/。使い方: OMP_NUM_THREADS=4 env/venv/bin/python analysis/06_main.py"""
import sys, os, json, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, 'analysis'); import lib_components as L
OUT = 'analysis/results'; pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_colwidth', 70, 'display.float_format', '{:.3f}'.format)
C = {t: L.DS(t) for t in sorted(os.listdir(L.EFF))}
for t, d in C.items(): assert np.isfinite(d.boot()).all(), t
UT = pd.read_csv('analysis/genes/universe.tsv', sep='\t'); sym = UT.set_index('ens').symbol
GROUPS = {'Chchd10': ['GSE273310'], 'Cox10': ['GSE224780'], 'Twinkle': ['GSE199201', 'GSE18119'], 'Polg': ['CRA022003', 'GSE21189']}; NONP = ['GSE156267', 'GSE217928', 'GSE330085']; NPN = {'GSE156267': 'mdx', 'GSE217928': '除神経', 'GSE330085': 'C26'}
def universe(groups, nonp, extra=None):
    u = None
    for t in [t for g in groups.values() for t in g] + nonp: u = C[t].genes if u is None else u.intersection(C[t].genes)
    if extra is not None: u = u.intersection(extra)
    return u.sort_values()
U = universe(GROUPS, NONP); assert set(U) == set(UT[UT.universe].ens), (len(U), int(UT.universe.sum()))   # 推定の前の確認で数えた集合と同じ
print('解析に使う遺伝子:', len(U))
def p1(res):
    n = sum(r['lo'] > 0 for r in res.values()); return n
def table(res, label=None):
    return pd.DataFrame([dict(group=(label or {}).get(k, k), pi_c=r['pi_c'], lower=r['lo'], upper=r['hi'], lower_gt_0=r['lo'] > 0, se=r['se'], boot_lo=r['boot_lo'], boot_hi=r['boot_hi'], boot_fail=r['boot_fail'], pi_n=r['pi_n'], pi_n_lo=r['pi_n_lo'], pi_n_hi=r['pi_n_hi'], specific_frac=r['specific_frac']) for k, r in res.items()])
# ================= 主の解析
M = L.Model(GROUPS, NONP, U, C); ch, vc, nh, vn = M.full(); ct, gam = M.loadings(ch, nh, vn); res = M.loo(); T = table(res); T.to_csv(f'{OUT}/prediction1.tsv', sep='\t', index=False)
print('\n=== 予測 1（1 つ抜き。グループごとの共通成分の係数と区間）'); print(T.to_string(index=False)); npos = p1(res); sd = float(np.std([r['pi_c'] for r in res.values()], ddof=1))
print(f'成立したグループ: {npos}／4 → 予測 1 は', '成立' if npos >= 3 else '不成立', f'／ 4 グループの係数の平均（点推定だけ） {np.mean([r["pi_c"] for r in res.values()]):.3f}、SD {sd:.3f}', '（0.45 を超える → 注記）' if sd > 0.45 else '（0.45 以下）')
rows = [dict(group=k, dataset=t, pi_c=a, pi_n=b, se_c=c, specific_frac=s) for k, r in res.items() for t, (a, b, c, s) in r['per_dataset'].items()]
rn = M.loo_nonp(); TN = table(rn, NPN); TN.to_csv(f'{OUT}/loo_non_primary.tsv', sep='\t', index=False); print('\n=== 非ミトのモデルの 1 つ抜き（記述のみ）'); print(TN[['group', 'pi_c', 'lower', 'upper', 'pi_n', 'pi_n_lo', 'pi_n_hi', 'specific_frac']].to_string(index=False))
rows += [dict(group='non_primary:' + NPN[t], dataset=t, pi_c=r['pi_c'], pi_n=r['pi_n'], se_c=r['se'], specific_frac=r['specific_frac']) for t, r in rn.items()]
MT = pd.DataFrame(rows); MT.to_csv(f'{OUT}/model_table_mouse.tsv', sep='\t', index=False); print('\n=== モデル選択表（マウス。a = π_c、b = π_n、モデル固有の変動の割合）'); print(MT.to_string(index=False))
rel = lambda m, v: 1 - v[:, 0].mean() / (m[:, 0] ** 2).mean()
comp = pd.DataFrame(dict(ens=U, symbol=sym.reindex(U).values, c_hat=ch[:, 0], vc=vc[:, 0], n_hat=nh[:, 0], vn=vn[:, 0], c_tilde=ct)); 
for k, name in enumerate(M.gn): comp['g_' + name] = M.GB[k][:, 0]
for t, b in zip(NONP, M.NB): comp['m_' + NPN[t]] = b[:, 0]
comp.to_csv(f'{OUT}/components_all_groups.tsv', sep='\t', index=False, float_format='%.5f')
print(f'\n=== 全グループの版: γ̂ = {gam:.3f}（ĉ のうち n̂ で説明される分の係数）、ĉ と n̂ の相関 {np.corrcoef(ch[:, 0], nh[:, 0])[0, 1]:.3f}、ĉ の信頼性 {rel(ch, vc):.3f}、n̂ の信頼性 {rel(nh, vn):.3f}')
print('グループの効果どうしの相関（Pearson）:'); print(comp[[c for c in comp if c.startswith(('g_', 'm_'))]].corr().round(2).to_string())
# 1 つ抜きの成分（証拠には使わない。記録だけ）
loo_c = {}
for k, name in enumerate(M.gn):
    chk, vck = L.mean_var([M.GB[j] for j in range(4) if j != k]); loo_c[name] = (chk, vck); comp2 = pd.DataFrame(dict(ens=U, c_hat=chk[:, 0], vc=vck[:, 0], c_tilde=M.loadings(chk, nh, vn)[0])); comp2.to_csv(f'{OUT}/components_loo_without_{name}.tsv', sep='\t', index=False, float_format='%.5f')
# ================= 副次解析
print('\n=== 副次解析')
# (1) DELE1 の 2×2 の交互作用との一致度
def apply_target(tag, chx, vcx, model=M):
    d = C[tag]; g = U.intersection(d.genes); i = U.get_indexer(g); j = d.genes.get_indexer(g); b = d.boot()[j].astype(float); v = d.fit['var'].values[j]
    pc, pn, s1, s2, sp = L.coef(b, v, chx[i], nh[i], vcx[i], vn[i], se=True); lo, hi, *_ = L.interval(pc[0], pc[1:], s1); return dict(n_genes=len(g), pi_c=pc[0], lower=lo, upper=hi, pi_n=pn[0], pi_n_lo=pn[0] - 1.96 * s2, pi_n_hi=pn[0] + 1.96 * s2, specific_frac=sp), i, j
ir = []
for tag in ('GSE273310_interaction', 'GSE273310_interaction_noGSM8425985'):
    for lab, (cx, vx) in (('全グループの ĉ', (ch, vc)), ('Chchd10 を抜いた ĉ', loo_c['Chchd10'])):
        r, i, j = apply_target(tag, cx, vx); cti = M.loadings(cx, nh, vn)[0][i]; e = C[tag].fit.effect.values[j]; r.update(target=tag, component=lab, pearson_c_tilde=np.corrcoef(cti, e)[0, 1], spearman_c_tilde=stats.spearmanr(cti, e)[0]); ir.append(r)
IR = pd.DataFrame(ir)[['target', 'component', 'n_genes', 'pi_c', 'lower', 'upper', 'pi_n', 'pi_n_lo', 'pi_n_hi', 'pearson_c_tilde', 'spearman_c_tilde']]; IR.to_csv(f'{OUT}/secondary_dele1_interaction.tsv', sep='\t', index=False)
print('(1) 2×2 の交互作用（G58R の効果の、Dele1-/- と Dele1+ の差）を成分に当てた係数。DELE1 に依存する応答なら負になる'); print(IR.to_string(index=False))
# (2)(4) 遺伝子リストとモジュールの、負荷量 c̃ への集中
MS = pd.read_csv('analysis/genes/modules.tsv', sep='\t'); MS['ens'] = MS.gene_id.str.split('.').str[0]
def enrich(load, name):
    out = []; r = stats.rankdata(load); top = load >= np.quantile(load, 0.95); bot = load <= np.quantile(load, 0.05)
    for gs, x in MS.groupby('gene_set', sort=False):
        m = U.isin(x.ens); n = int(m.sum())
        if n < 5: continue
        auc = (r[m].mean() - (n + 1) / 2) / (len(load) - n); out.append(dict(component=name, gene_set=gs, n_in_universe=n, mean_loading=load[m].mean(), median_loading=np.median(load[m]), auc=auc, frac_top5pct=top[m].mean(), frac_bottom5pct=bot[m].mean(), frac_positive=(load[m] > 0).mean()))
    return out
EN = pd.DataFrame(enrich(ct, 'c̃（全グループ）') + enrich(M.loadings(*loo_c['Chchd10'][:1], nh, vn)[0] if False else M.loadings(loo_c['Chchd10'][0], nh, vn)[0], 'c̃（Chchd10 を抜いた版）') + enrich(nh[:, 0], 'n̂（参考）')); EN.to_csv(f'{OUT}/secondary_gene_set_concentration.tsv', sep='\t', index=False)
print(f'\n(2)(4) 先行研究のリストと機能モジュールの、負荷量への集中（記述。AUC 0.5 = 集中なし、全体の c̃ の平均 {ct.mean():.3f}、SD {ct.std():.3f}）'); print(EN[EN.component != 'n̂（参考）'].to_string(index=False)); print(EN[EN.component == 'n̂（参考）'][['gene_set', 'n_in_universe', 'mean_loading', 'auc', 'frac_top5pct']].to_string(index=False))
top = comp.assign(rank=stats.rankdata(-comp.c_tilde)).sort_values('c_tilde', ascending=False); top.head(100).to_csv(f'{OUT}/c_tilde_top100.tsv', sep='\t', index=False, float_format='%.4f'); top.tail(100).to_csv(f'{OUT}/c_tilde_bottom100.tsv', sep='\t', index=False, float_format='%.4f')
print('c̃ の上位 30:', ', '.join(top.symbol.head(30))); print('c̃ の下位 30:', ', '.join(top.symbol.tail(30)[::-1]))
# (3) 指標遺伝子の一覧（記述のみ）
IND = ['Fgf21', 'Gdf15', 'Atf4', 'Atf5', 'Ddit3', 'Asns', 'Psat1', 'Phgdh', 'Mthfd2', 'Shmt2', 'Trib3']; ie = UT[UT.symbol.isin(IND)].drop_duplicates('symbol').set_index('symbol').ens; ind = []
for t in ['GSE273310', 'GSE224780', 'GSE199201', 'GSE18119', 'PRJEB73353', 'CRA022003', 'GSE21189'] + NONP:
    f = C[t].fit
    for g in IND:
        if ie[g] in f.index: r = f.loc[ie[g]]; q = stats.t.ppf(0.975, r.df); ind.append(dict(dataset=t, gene=g, passed=True, log2_diff=r.effect, lower=r.effect - q * r.se, upper=r.effect + q * r.se, in_universe=ie[g] in U))
        else: ind.append(dict(dataset=t, gene=g, passed=False, log2_diff=np.nan, lower=np.nan, upper=np.nan, in_universe=ie[g] in U))
I = pd.DataFrame(ind); I.to_csv(f'{OUT}/secondary_indicator_genes.tsv', sep='\t', index=False, float_format='%.3f')
print('\n(3) 指標遺伝子（log2 の差。空欄は基準を通らなかった。* は 95% 区間が 0 をまたがない）'); I['cell'] = [('' if not p else f'{e:+.2f}' + ('*' if (lo > 0 or hi < 0) else '')) for p, e, lo, hi in zip(I.passed, I.log2_diff, I.lower, I.upper)]; print(I.pivot(index='gene', columns='dataset', values='cell').reindex(IND).to_string()); print('共通部分に入っている指標遺伝子:', [g for g in IND if ie[g] in U])
# ================= 感度分析
print('\n=== 感度分析（予測 1 の形で。グループごとの π_c と区間の下限、成立数）')
SX = set(pd.read_csv('analysis/genes/gene_chr.tsv', sep='\t', header=None, names=['ens', 'chr']).query('chr in ["chrX", "chrY"]').ens); OLD = pd.Index(open('analysis/genes/GSE224780_old_criterion.txt').read().split())
def sub(groups, old, new): return {k: [new if t == old else t for t in v] for k, v in groups.items()}
def drop(groups, tag): return {k: [t for t in v if t != tag] for k, v in groups.items() if [t for t in v if t != tag]}
S = [('0 主の解析', GROUPS, NONP, {}),
     ('1 Chchd10 のグループを外す', {k: v for k, v in GROUPS.items() if k != 'Chchd10'}, NONP, {}),
     ('2 RNA-seq だけ（アレイ 2 件を外す）', drop(drop(GROUPS, 'GSE18119'), 'GSE21189'), NONP, {}),
     ('3 グループ内を精度で重みづけた平均', GROUPS, NONP, dict(weighted=True)),
     ('4 GSE198229 を 5 つめのグループに', dict(GROUPS, mtDNA_GSE198229=['GSE198229']), NONP, {}),
     ('4 同、ANT1 欠損を除く', dict(GROUPS, mtDNA_GSE198229=['GSE198229_noANT1']), NONP, {}),
     ('5 Dele1 の接合型を共変量に', sub(GROUPS, 'GSE273310', 'GSE273310_zygosity'), NONP, {}),
     ('7 G_Control_Rep2 を除く', sub(GROUPS, 'GSE273310', 'GSE273310_noControlRep2'), NONP, {}),
     ('7 GSM5966620 を除く', sub(GROUPS, 'GSE199201', 'GSE199201_noGSM5966620'), NONP, {}),
     ('8 性染色体の遺伝子を除く', GROUPS, NONP, dict(exclude=SX)),
     ('9 n̂ を mdx だけで', GROUPS, ['GSE156267'], {}), ('9 n̂ を除神経だけで', GROUPS, ['GSE217928'], {}), ('9 n̂ を C26 だけで', GROUPS, ['GSE330085'], {}),
     ('10 GSE273310 を Dataset EV7 のカウントで', sub(GROUPS, 'GSE273310', 'GSE273310_EV7counts'), NONP, {}),
     ('13 GSE21189 を Polg から外す', drop(GROUPS, 'GSE21189'), NONP, {}),
     ('14a GSE224780 の 100 万未満の対照 4 本を除く', sub(GROUPS, 'GSE224780', 'GSE224780_drop_lt1M'), NONP, {}),
     ('14b Cox10 のグループを外す', {k: v for k, v in GROUPS.items() if k != 'Cox10'}, NONP, {}),
     ('14c GSE224780 を共通の深度に間引く', sub(GROUPS, 'GSE224780', 'GSE224780_thinned'), NONP, {}),
     ('16 GSE224780 の遺伝子を旧基準で絞る', GROUPS, NONP, dict(restrict=OLD)),
     ('17 PRJEB73353 を Twinkle に入れる', dict(GROUPS, Twinkle=['GSE199201', 'GSE18119', 'PRJEB73353']), NONP, {})]
sr = []; sl = {}
for name, g, n, opt in S:
    u = universe(g, n, opt.get('restrict'))
    if 'exclude' in opt: u = u[~u.isin(opt['exclude'])]
    m = L.Model(g, n, u, C, weighted=opt.get('weighted', False)); r = m.loo(); c_, v_, n_, vn_ = m.full(); lt = m.loadings(c_, n_, vn_)[0]; cm = u.intersection(U); sl[name] = pd.Series(lt, index=u)
    row = dict(analysis=name, n_genes=len(u), n_groups=len(g), n_lower_gt_0=p1(r), cor_c_tilde_with_main=np.corrcoef(pd.Series(lt, index=u)[cm], pd.Series(ct, index=U)[cm])[0, 1])
    for k in list(GROUPS) + ['mtDNA_GSE198229']:
        if k in r: row[k] = r[k]['pi_c']; row[k + '_lo'] = r[k]['lo']; row[k + '_hi'] = r[k]['hi']
    sr.append(row)
SR = pd.DataFrame(sr); SR.to_csv(f'{OUT}/sensitivity_prediction1.tsv', sep='\t', index=False, float_format='%.4f')
f = lambda r, k: '' if pd.isna(r.get(k)) else f"{r[k]:.2f} [{r[k + '_lo']:.2f}, {r[k + '_hi']:.2f}]"
P = pd.DataFrame([dict(analysis=r['analysis'], genes=r['n_genes'], **{k: f(r, k) for k in list(GROUPS) + ['mtDNA_GSE198229']}, n_pos=f"{r['n_lower_gt_0']}／{r['n_groups']}", r_main=round(r['cor_c_tilde_with_main'], 3)) for r in sr]); print(P.to_string(index=False))
json.dump(dict(n_genes=len(U), gamma=float(gam), n_pos=int(npos), sd_group_coef=sd), open(f'{OUT}/summary.json', 'w'))
