#!/usr/bin/env python3
"""Phase 4（事前登録 第 1.2 版）: 予測 2、3、5、6、7 の判定、副次解析、感度分析。対象データの効果は 01_target_effects.R が作ったものを読む。
使い方: OMP_NUM_THREADS=4 env/venv/bin/python analysis/p4/02_phase4.py dry    … 代役のデータで通しの確認（取り置きデータは読まない）
        OMP_NUM_THREADS=4 env/venv/bin/python analysis/p4/02_phase4.py real   … 本番
出力: analysis/p4/<mode>/results/。処理の順番は末尾の main() のとおり（事前登録 16 節の 4）。"""
import sys, os, json, yaml, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, 'analysis'); sys.path.insert(0, 'analysis/p4'); sys.path.insert(0, 'sim')
import lib_components as L, lib_p4 as P
MODE = sys.argv[1]; assert MODE in ('dry', 'real'); BASE = f'analysis/p4/{MODE}'; OUT = f'{BASE}/results'; os.makedirs(OUT, exist_ok=True)
pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_colwidth', 80, 'display.float_format', '{:.3f}'.format)
T = yaml.safe_load(open(f'analysis/p4/targets_{MODE}.yaml'))
C = {t: L.DS(t) for t in sorted(os.listdir(L.EFF))}                                   # 推定用のマウスのデータ（Phase 3 で作ったもの）
TC = {t: P.TDS(f'{BASE}/effects', t) for t in sorted(os.listdir(f'{BASE}/effects'))}  # 対象データ
UT = pd.read_csv('analysis/genes/universe.tsv', sep='\t'); sym = UT.set_index('ens').symbol; hsym = UT.dropna(subset=['human_symbol']).drop_duplicates('human_symbol').set_index('human_symbol').ens
MDX = 'GSE156267_regrouped'
GROUPS = {'Chchd10': ['GSE273310'], 'Cox10': ['GSE224780'], 'Twinkle': ['GSE199201', 'GSE18119'], 'Polg': ['CRA022003', 'GSE21189']}; NONP = [MDX, 'GSE217928', 'GSE330085']; NPN = {MDX: 'mdx（組み直し）', 'GSE217928': '除神経', 'GSE330085': 'C26'}
def universe(groups, nonp, restrict=None, exclude=None):
    u = None
    for t in [t for g in groups.values() for t in g] + nonp: u = C[t].genes if u is None else u.intersection(C[t].genes)
    if restrict is not None: u = u.intersection(restrict)
    if exclude is not None: u = u[~u.isin(exclude)]
    return u.sort_values()
def model(groups=GROUPS, nonp=NONP, weighted=False, **kw): return L.Model(groups, nonp, universe(groups, nonp, **kw), C, weighted=weighted)
def has(*tags): return all(t in TC for t in tags)

def predictions(M, label, tg=None):
    """1 つのモデル（成分の作り方）で、予測 2、3、5、6、7 を判定する。2 成分（主）と 1 成分（感度分析 20）の両方を返す。"""
    tg = tg or T; ch, vc, nh, vn = M.full(); cache = {}; rows = []
    def F(t):
        if t not in cache: cache[t] = P.fit_target(TC[t], M.U, ch, vc, nh, vn)
        return cache[t]
    def add(pred, design, r, verdict, tags, note=''): rows.append(dict(analysis=label, design=design, prediction=pred, estimate=r['est'], lower=r['lower'], upper=r['upper'], se=r['se'], boot_fail=r.get('boot_fail', np.nan), verdict=verdict, n_genes='/'.join(str(F(t)['n_genes']) for t in tags), datasets=', '.join(tags), note=note))
    for design, w in (('2 成分（主）', 'pc'), ('1 成分（感度分析 20）', 'p1')):
        if has(*tg['P2']):
            f = [F(t) for t in tg['P2']]; fn = [x for x in f if x['tag'] != tg['P2_drop_for_sensitivity']]; r = P.pooled(f, w); rn = P.pooled(fn, w)
            add('2', design, r, P.read_rule(r, side=rn['est']), tg['P2']); add('2（GSE18715 を除く。併記）', design, rn, P.read_rule(rn), [x['tag'] for x in fn])
            for x in f: add('2 の個別', design, P.pooled([x], w), '', [x['tag']])
            ex = [t for t in tg.get('P2_extra', []) if has(t)]
            if ex: add('2 に GSE1462・GSE42986 を加えた統合（感度分析 6。併記のみ）', design, P.pooled(f + [F(t) for t in ex], w), '', tg['P2'] + ex); [add('2 の追加の個別', design, P.pooled([F(t)], w), '', [t]) for t in ex]
        if has(tg['P3']): r = P.pooled([F(tg['P3'])], w); add('3', design, r, P.read_rule(r), [tg['P3']])
        if has(tg['P6']):
            r = P.pooled([F(tg['P6'])], w); add('6', design, r, '成立（下限 > 0）' if r['lower'] > 0 else '不成立', [tg['P6']])
            for t in tg.get('P6_arms', []):
                if has(t): add('6 の阻害剤ごと（併記）', design, P.pooled([F(t)], w), '', [t])
        if has(tg['P7']): r = P.pooled([F(tg['P7'])], w); add('7', design, r, '成立（上限 < 0.3）' if r['upper'] < 0.3 else '不成立', [tg['P7']])
    if has(*tg['P5']):
        f = [F(t) for t in tg['P5']]; r = P.pooled(f, 'pn'); add('5', '2 成分（主）', r, '成立（下限 > 0）' if r['lower'] > 0 else '不成立', tg['P5'], '非特異的傷害成分の係数、解析的な区間')
        for x in f: add('5 の個別', '2 成分（主）', P.pooled([x], 'pn'), '', [x['tag']])
    return pd.DataFrame(rows), cache

def main():
    log = open(f'{OUT}/log.txt', 'w')
    def say(*a):
        s = ' '.join(str(x) for x in a); print(s, flush=True); log.write(s + '\n'); log.flush()
    # ===== 1. マウス（第 1.2 版。GSE156267 は組み直し）。予測 1 は事後解析
    M = model(); U = M.U; ch, vc, nh, vn = M.full(); ct, gam = M.loadings(ch, nh, vn); rel = lambda m, v: 1 - v[:, 0].mean() / (m[:, 0] ** 2).mean()
    say(f'=== 1. マウス（第 1.2 版）: 解析に使う遺伝子 {len(U)}、ĉ の信頼性 {rel(ch, vc):.3f}、n̂ の信頼性 {rel(nh, vn):.3f}、ĉ と n̂ の相関 {np.corrcoef(ch[:, 0], nh[:, 0])[0, 1]:.3f}、γ̂ {gam:.3f}')
    res = M.loo(); p1 = pd.DataFrame([dict(group=k, pi_c=r['pi_c'], lower=r['lo'], upper=r['hi'], lower_gt_0=r['lo'] > 0, boot_fail=r['boot_fail'], pi_n=r['pi_n'], specific_frac=r['specific_frac']) for k, r in res.items()]); p1.to_csv(f'{OUT}/prediction1_posthoc.tsv', sep='\t', index=False)
    sd = float(np.std(p1.pi_c, ddof=1)); say('予測 1（事後解析。訂正後の群分け）'); say(p1.to_string(index=False)); say(f'成立 {int(p1.lower_gt_0.sum())}／4、係数の SD {sd:.3f}', '（0.45 を超える → ヒトと筋管の区間が狭すぎるおそれ、と注記。X6）' if sd > 0.45 else '')
    say('（登録どおりの群分けでの結果は analysis/RESULTS_phase3_v1.1.md: 不成立・判定不能）')
    comp = pd.DataFrame(dict(ens=U, symbol=sym.reindex(U).values, c_hat=ch[:, 0], vc=vc[:, 0], n_hat=nh[:, 0], vn=vn[:, 0], c_tilde=ct)); comp.to_csv(f'{OUT}/components.tsv', sep='\t', index=False, float_format='%.5f')
    # ===== 2. 予測 2、3、5、6、7（主解析）
    say('\n=== 2. 予測 2、3、5、6、7'); R, fits = predictions(M, '主解析'); R.to_csv(f'{OUT}/predictions.tsv', sep='\t', index=False); main2 = R[R.design == '2 成分（主）']
    say(main2[['prediction', 'estimate', 'lower', 'upper', 'boot_fail', 'verdict', 'n_genes', 'datasets']].to_string(index=False))
    say('\n結論（読み方の規則。9 節）:'); [say(f"  予測 {r.prediction}: {r.estimate:.3f} [{r.lower:.3f}, {r.upper:.3f}] → {r.verdict}") for r in main2[main2.verdict != ''].itertuples()]
    # ===== 3. 副次解析
    say('\n=== 3. 副次解析')
    MS = pd.read_csv('analysis/genes/modules.tsv', sep='\t'); MS['ens'] = MS.gene_id.str.split('.').str[0]
    # 3a モデル選択表（a = π_c、b = π_n、モデル固有の変動の割合。機能モジュールごとの再現度 = モジュールの遺伝子での、効果と c̃ の相関）
    cts = pd.Series(ct, index=U); rows = []
    def modr(eff):
        o = {}
        for gs, x in MS.groupby('gene_set', sort=False):
            g = eff.index.intersection(U).intersection(x.ens)
            if len(g) >= 5: o['r_' + gs.split('（')[0]] = float(np.corrcoef(eff[g], cts[g])[0, 1])
        return o
    for k, r in res.items():
        for t, (a, b, s, sp) in r['per_dataset'].items(): rows.append(dict(kind='マウス・ミト（1 つ抜き）', model=f'{k} {t}', a=a, b=b, specific_frac=sp, **modr(C[t].fit.effect)))
    for t, r in M.loo_nonp().items(): rows.append(dict(kind='マウス・非ミト（1 つ抜き）', model=NPN[t], a=r['pi_c'], b=r['pi_n'], specific_frac=r['specific_frac'], note='' if np.isfinite(r['pi_c']) else '計算できない', **modr(C[t].fit.effect)))
    for t, f in fits.items(): rows.append(dict(kind='対象データ', model=t, a=float(f['pc'][0]), b=float(f['pn'][0]), specific_frac=f['spec'], **modr(TC[t].fit.effect)))
    for lab, t in T.get('descriptive', {}).items():
        if has(t) and t not in fits: f = P.fit_target(TC[t], U, ch, vc, nh, vn); fits[t] = f; rows.append(dict(kind='対象データ（記述）', model=lab, a=float(f['pc'][0]), b=float(f['pn'][0]), specific_frac=f['spec'], **modr(TC[t].fit.effect)))
    MT = pd.DataFrame(rows); MT.to_csv(f'{OUT}/model_table.tsv', sep='\t', index=False, float_format='%.4f'); say('(a) モデル選択表'); say(MT.iloc[:, :6].to_string(index=False))
    # 3b 指標遺伝子の一覧
    IND = ['Fgf21', 'Gdf15', 'Atf4', 'Atf5', 'Ddit3', 'Asns', 'Psat1', 'Phgdh', 'Mthfd2', 'Shmt2', 'Trib3']; ie = UT[UT.symbol.isin(IND)].drop_duplicates('symbol').set_index('symbol').ens; ind = []
    for src, tags in ((C, ['GSE273310', 'GSE224780', 'GSE199201', 'GSE18119', 'PRJEB73353', 'CRA022003', 'GSE21189'] + NONP), (TC, list(TC))):
        for t in tags:
            f = src[t].fit
            for g in IND:
                if ie[g] in f.index: r = f.loc[ie[g]]; q = stats.t.ppf(0.975, r.df); ind.append(dict(dataset=t, gene=g, passed=True, log2_diff=r.effect, lower=r.effect - q * r.se, upper=r.effect + q * r.se))
                else: ind.append(dict(dataset=t, gene=g, passed=False))
    I = pd.DataFrame(ind); I.to_csv(f'{OUT}/indicator_genes.tsv', sep='\t', index=False, float_format='%.3f'); I['cell'] = [('' if not p else f'{e:+.2f}' + ('*' if (lo > 0 or hi < 0) else '')) for p, e, lo, hi in zip(I.passed, I.log2_diff, I.lower, I.upper)]
    say('\n(b) 指標遺伝子（log2 の差。空欄は基準を通らない・測られていない。* は 95% 区間が 0 をまたがない）'); say(I.pivot(index='dataset', columns='gene', values='cell').reindex(columns=IND).to_string())
    # 3c 機能モジュールへの集中（負荷量 c̃）。主は Quirós、感度分析 12 は Reactome R-HSA-380994（同じ表に並ぶ）
    def enrich(load, name):
        o = []; rk = stats.rankdata(load); top = load >= np.quantile(load, 0.95); bot = load <= np.quantile(load, 0.05)
        for gs, x in MS.groupby('gene_set', sort=False):
            m = U.isin(x.ens); n = int(m.sum())
            if n >= 5: o.append(dict(component=name, gene_set=gs, n_in_universe=n, mean_loading=load[m].mean(), auc=(rk[m].mean() - (n + 1) / 2) / (len(load) - n), frac_top5pct=top[m].mean(), frac_bottom5pct=bot[m].mean(), frac_positive=(load[m] > 0).mean()))
        return o
    EN = pd.DataFrame(enrich(ct, 'c̃') + enrich(nh[:, 0], 'n̂（参考）')); EN.to_csv(f'{OUT}/module_concentration.tsv', sep='\t', index=False, float_format='%.4f'); say('\n(c) 機能モジュールと先行研究のリストの、負荷量 c̃ への集中（AUC 0.5 = 集中なし）'); say(EN[EN.component == 'c̃'].drop(columns='component').to_string(index=False))
    # 3d DELE1（2×2 の交互作用を成分に当てる。Chchd10 を抜いた ĉ も）
    K = list(GROUPS); chx, vcx = L.mean_var([M.GB[j] for j in range(4) if K[j] != 'Chchd10']); dr = []
    for tag in ('GSE273310_interaction', 'GSE273310_interaction_noGSM8425985'):
        for lab, (cx, vx) in (('全グループの ĉ', (ch, vc)), ('Chchd10 を抜いた ĉ', (chx, vcx))):
            f = P.fit_target(C[tag], U, cx, vx, nh, vn); r = P.pooled([f], 'pc'); g = U.intersection(C[tag].genes); lt = pd.Series(M.loadings(cx, nh, vn)[0], index=U)[g]; e = C[tag].fit.effect[g]
            dr.append(dict(target=tag, component=lab, n_genes=len(g), pi_c=r['est'], lower=r['lower'], upper=r['upper'], pi_n=float(f['pn'][0]), pearson_c_tilde=np.corrcoef(lt, e)[0, 1], spearman_c_tilde=stats.spearmanr(lt, e)[0]))
    DR = pd.DataFrame(dr); DR.to_csv(f'{OUT}/dele1_interaction.tsv', sep='\t', index=False, float_format='%.4f'); say('\n(d) DELE1: 2×2 の交互作用（G58R の効果の、Dele1-/- と Dele1+ の差）を成分に当てた係数'); say(DR.to_string(index=False))
    # 3e 1 成分の設計での係数の一覧（記述。共通成分と似た別の応答を区別できない）
    one = []; add1 = lambda kind, name, f: one.append(dict(kind=kind, dataset=name, n_genes=f['n_genes'], **{k: v for k, v in P.pooled([f], 'p1').items() if k in ('est', 'lower', 'upper', 'boot_fail')}))
    for k in K:
        cx, vx = L.mean_var([M.GB[j] for j in range(4) if K[j] != k])
        for t in GROUPS[k]: add1('マウス・ミト（そのグループを抜いた ĉ）', f'{k} {t}', P.fit_target(C[t], U, cx, vx, nh, vn))
        if k == 'Twinkle': add1('感度分析用（Twinkle を抜いた ĉ）', 'PRJEB73353', P.fit_target(C['PRJEB73353'], U, cx, vx, nh, vn))
    for t in NONP: add1('マウス・非ミト（全グループの ĉ）', NPN[t], P.fit_target(C[t], U, ch, vc, nh, vn))
    for t in ('GSE198229', 'GSE198229_noANT1'): add1('感度分析用（全グループの ĉ）', t, P.fit_target(C[t], U, ch, vc, nh, vn))
    for t, f in fits.items(): add1('対象データ', t, f)
    O = pd.DataFrame(one); O.to_csv(f'{OUT}/one_component_coefficients.tsv', sep='\t', index=False, float_format='%.4f'); say('\n(e) 1 成分の設計での係数の一覧（記述のみ。係数が正でも共通成分があることの証拠にはしない）'); say(O.to_string(index=False))
    # 3f タンパク質の層（PXD020181）: c̃ の上位 5%・下位 5% の遺伝子で、タンパク質の変化（患者 対 対照の log2 の差）が同じ向きか
    pr = T.get('protein', {}); pf = f'{BASE}/protein_log2_ratio.tsv'
    if MODE == 'dry': e = TC[pr['tag']].fit.effect; prot = pd.Series(e.values, index=e.index)
    elif os.path.exists(pf): x = pd.read_csv(pf, sep='\t'); x['ens'] = x.human_symbol.map(hsym); prot = x.dropna(subset=['ens', 'log2_ratio']).drop_duplicates('ens').set_index('ens').log2_ratio
    else: prot = None
    if prot is not None:
        g = U.intersection(prot.index); l = cts[g]; p_ = prot[g]; hi = l >= np.quantile(ct, 0.95); lo = l <= np.quantile(ct, 0.05)
        PR = pd.DataFrame([dict(set='c̃ の上位 5%', n=int(hi.sum()), frac_protein_up=float((p_[hi] > 0).mean()), median_log2=float(p_[hi].median())), dict(set='c̃ の下位 5%', n=int(lo.sum()), frac_protein_up=float((p_[lo] > 0).mean()), median_log2=float(p_[lo].median())), dict(set='測られた全部', n=len(g), frac_protein_up=float((p_ > 0).mean()), median_log2=float(p_.median()), spearman_with_c_tilde=float(stats.spearmanr(l, p_)[0]))])
        PR.to_csv(f'{OUT}/protein_direction.tsv', sep='\t', index=False, float_format='%.4f'); say('\n(f) タンパク質の層（記述）' + ('【代役】' if MODE == 'dry' else '')); say(PR.to_string(index=False))
    else: say('\n(f) タンパク質の層: 入力（protein_log2_ratio.tsv）がない')
    # 3g 階層ベイズ（補足。予測 2、3 の横に併記。判定には使わない）
    import loo_bayes
    def bayes(tags):
        g = U
        for t in tags: g = g.intersection(TC[t].genes)
        gs = lambda tt: (sum(C[t].fit.effect[g].values for t in tt) / len(tt), sum(C[t].fit['var'][g].values for t in tt) / len(tt) ** 2)
        m, s, ok = loo_bayes.fit([gs(GROUPS[k]) for k in K], [(C[t].fit.effect[g].values, C[t].fit['var'][g].values) for t in NONP], [(TC[t].fit.effect[g].values, TC[t].fit['var'][g].values) for t in tags]); return dict(n_genes=len(g), a=m, sd=s, lower=m - 1.96 * s, upper=m + 1.96 * s, converged=ok)
    br = []
    if has(*T['P2']): br.append(dict(target='予測 2（3 コホートの統合）', **bayes(T['P2']))); br.append(dict(target='予測 2（GSE18715 を除く）', **bayes([t for t in T['P2'] if t != T['P2_drop_for_sensitivity']])))
    if has(T['P3']): br.append(dict(target='予測 3（内部対比）', **bayes([T['P3']])))
    BR = pd.DataFrame(br); BR.to_csv(f'{OUT}/bayes.tsv', sep='\t', index=False, float_format='%.4f'); say('\n(g) 階層ベイズ（補足）'); say(BR.to_string(index=False))
    # ===== 4. 感度分析（事前登録 11 節の順）
    say('\n=== 4. 感度分析（11 節の順）')
    SX = set(pd.read_csv('analysis/genes/gene_chr.tsv', sep='\t', header=None, names=['ens', 'chr']).query('chr in ["chrX", "chrY"]').ens); OLD = pd.Index(open('analysis/genes/GSE224780_old_criterion.txt').read().split())
    sub = lambda old, new: {k: [new if t == old else t for t in v] for k, v in GROUPS.items()}; drop = lambda tag: {k: [t for t in v if t != tag] for k, v in GROUPS.items() if [t for t in v if t != tag]}; wo = lambda k: {a: b for a, b in GROUPS.items() if a != k}
    S = [('1 Chchd10 のグループを外す', dict(groups=wo('Chchd10'))), ('2 RNA-seq だけ（アレイ 2 件を外す）', dict(groups={k: [t for t in v if t not in ('GSE18119', 'GSE21189')] for k, v in GROUPS.items()})),
         ('3 グループ内を精度で重みづけた平均', dict(weighted=True)), ('4 GSE198229 を 5 つめのグループに', dict(groups=dict(GROUPS, mtDNA=['GSE198229']))), ('4 同、ANT1 欠損を除く', dict(groups=dict(GROUPS, mtDNA=['GSE198229_noANT1']))),
         ('5 Dele1 の接合型を共変量に', dict(groups=sub('GSE273310', 'GSE273310_zygosity'))), ('6 GSE18715 を除く／GSE1462・GSE42986 を加える', None),
         ('7 G_Control_Rep2 を除く', dict(groups=sub('GSE273310', 'GSE273310_noControlRep2'))), ('7 GSM5966620 を除く', dict(groups=sub('GSE199201', 'GSE199201_noGSM5966620'))), ('8 性染色体の遺伝子を除く', dict(exclude=SX)),
         ('9 n̂ を除神経だけで', dict(nonp=['GSE217928'])), ('9 n̂ を mdx（組み直し）だけで', dict(nonp=[MDX])), ('9 n̂ を C26 だけで', dict(nonp=['GSE330085'])),
         ('10 GSE273310 を Dataset EV7 のカウントで', dict(groups=sub('GSE273310', 'GSE273310_EV7counts'))), ('11 借り先のない分散を 0.5 倍・2 倍', None), ('12 ミトコンドリアストレス共通応答を Reactome R-HSA-380994 に', None),
         ('13 GSE21189 を Polg から外す', dict(groups=drop('GSE21189'))), ('14a GSE224780 の 100 万未満の対照 4 本を除く', dict(groups=sub('GSE224780', 'GSE224780_drop_lt1M'))), ('14b Cox10 のグループを外す', dict(groups=wo('Cox10'))), ('14c GSE224780 を共通の深度に間引く', dict(groups=sub('GSE224780', 'GSE224780_thinned'))),
         ('15 GSE132234 を著者のカウント表で／GSE221210 の急性運動の実験の対照どうし', 'alt'), ('16 GSE224780 の遺伝子を旧基準で絞る', dict(restrict=OLD)), ('17 PRJEB73353 を Twinkle に入れる', dict(groups=dict(GROUPS, Twinkle=['GSE199201', 'GSE18119', 'PRJEB73353']))),
         ('18 n̂ を mdx（組み直し）と除神経の 2 モデルで', dict(nonp=[MDX, 'GSE217928'])), ('19 GSE156267 を外す（n̂ は除神経と C26）', dict(nonp=['GSE217928', 'GSE330085'])), ('20 1 成分の設計で予測 2、3、6、7', None), ('21 内部対比のジストロフィー側から CMD 3 例を外す（11 例）', 'p3alt'),
         ('22 GSE43698 で登録の性別を共変量に', 'S22'), ('23 GSE43698 から性別の食い違う 5 本を除く', 'S23'), ('24 GSE43698 から GSM1068575 だけを除く', 'S24')]
    allr = [R.assign(n_genes_model=len(U))]; notes = {'6 GSE18715 を除く／GSE1462・GSE42986 を加える': '主解析の表の「2（GSE18715 を除く。併記）」「2 に GSE1462・GSE42986 を加えた統合」の行', '11 借り先のない分散を 0.5 倍・2 倍': 'シミュレーションの設定についての項目で、実データには借りた分散がない（該当なし）', '12 ミトコンドリアストレス共通応答を Reactome R-HSA-380994 に': '副次解析 (c) の表の Reactome の行', '20 1 成分の設計で予測 2、3、6、7': '主解析の表の「1 成分（感度分析 20）」の行'}
    for name, spec in S:
        if spec is None: say(f'{name}: {notes[name]}'); continue
        if spec == 'alt':
            tg = dict(T); alt = T.get('alt', {}); done = []
            for k in ('P6', 'P7'):
                if alt.get(k) and has(alt[k]): tg[k] = alt[k]; done.append(k)
            tg['P6_arms'] = []
            if not done: say(f'{name}: 入力がない'); continue
            r, _ = predictions(M, name, tg); r = r[r.prediction.isin([k[1] for k in done])]; allr.append(r.assign(n_genes_model=len(U))); continue
        if spec == 'p3alt':
            if not (T.get('P3_noCMD') and has(T['P3_noCMD'])): say(f'{name}: 入力がない'); continue
            r, _ = predictions(M, name, dict(T, P3=T['P3_noCMD'])); allr.append(r[r.prediction == '3'].assign(n_genes_model=len(U))); continue
        if isinstance(spec, str):
            o = T.get(spec)
            if not o or not has(*(o.get('P2', []) + [o['P3']])): say(f'{name}: 入力がない'); continue
            r, _ = predictions(M, name, dict(T, **o)); keep = (['2', '2（GSE18715 を除く。併記）'] if 'P2' in o else []) + ['3']; allr.append(r[r.prediction.isin(keep)].assign(n_genes_model=len(U))); continue
        m = model(**spec); r, _ = predictions(m, name); allr.append(r.assign(n_genes_model=len(m.U)))
    A = pd.concat(allr, ignore_index=True); A.to_csv(f'{OUT}/sensitivity_predictions.tsv', sep='\t', index=False, float_format='%.4f')
    key = A[A.prediction.isin(['2', '3', '5', '6', '7']) & (A.design == '2 成分（主）')].copy(); key['cell'] = [f'{e:.2f} [{l:.2f}, {u:.2f}] {v.split("（")[0]}' if np.isfinite(e) else '計算できない' for e, l, u, v in zip(key.estimate, key.lower, key.upper, key.verdict)]
    order = list(dict.fromkeys(key.analysis)); pv = key.pivot(index='analysis', columns='prediction', values='cell').reindex(order); pv.insert(0, 'genes', key.drop_duplicates('analysis').set_index('analysis').n_genes_model.reindex(order)); say(pv.to_string())
    k1 = A[(A.analysis == '主解析') & (A.design != '2 成分（主）') & A.prediction.isin(['2', '3', '6', '7'])]; say('\n20 1 成分の設計での判定:'); say(k1[['prediction', 'estimate', 'lower', 'upper', 'verdict']].to_string(index=False))
    json.dump(dict(mode=MODE, n_genes=len(U), p1_n_pos=int(p1.lower_gt_0.sum()), sd_group_coef=sd, targets=sorted(TC)), open(f'{OUT}/summary.json', 'w'), ensure_ascii=False, indent=1); log.close()
if __name__ == '__main__': main()
