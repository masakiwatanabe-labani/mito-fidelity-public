#!/usr/bin/env python3
"""新設計（指示書 第 6 版）のシミュレーション。主役は「一次的ミトコンドリア障害の共通成分 c」。

生成:  モデル m（グループ k）の遺伝子 g の効果 = comp_m × ( a_k·c_g + b_k·n_g + u_kg + v_mg )  ＋ 測定誤差
        u: グループ固有の変動、v: データセット固有の変動（u の半分の大きさ）、comp: アレイの圧縮（RNA-seq は 1）
推定:  グループの効果 g_k = グループ内のデータセットの効果の単純平均
        ĉ = 推定に使うグループの g_k の平均。誤差分散 vc = グループ間の標本分散 ÷ グループ数（測定誤差と固有の変動の両方を含む）
        n̂ = 一次的な原因がミトコンドリアにないモデルの効果の平均。vn も同じ作り方
        対象データの効果 b を (ĉ, n̂) に重みつき回帰し、X'WX から Σw·vc、Σw·vn を引く（eiv）
1 つ抜き: ミトのグループを 1 つ抜いて ĉ を作り、抜いたグループの各データセットに当てる。非ミトのモデルも 1 つ抜いて n̂ を作り、抜いたモデルに当てる
区間:  共通成分の係数は個体の再標本化の percentile 区間（推定用と対象の全データで個体を取り直し、ĉ・n̂・vc・vn から係数までをやり直す。
        vc はグループ間の分散から作るので、取り直しで増える誤差も自動で入る＝旧設計の「補正を 2 回」に当たる）。重み（対象データの分散）は固定
        非特異的傷害成分の係数は解析的な区間（スコアを補正したサンドイッチ分散）
世界:  A = 共通成分がある（非ミトは a = 0）／ B = 共通成分がない（各グループは固有の変化だけ）／ C = 非ミトのモデルも同じだけ共通成分を持つ
使い方: OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 env/venv/bin/python sim/loo_sim.py <config.yaml> <out_base> <workers>
"""
import os, sys, time, json, itertools
os.environ.setdefault('XLA_FLAGS', '--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'); os.environ.setdefault('JAX_ENABLE_X64', '1')
import numpy as np, yaml
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate_v2 as S
F = np.float32
WORLDS = ('A', 'B', 'C')

def shrink(s2, df, d0=4.0): return (d0 * np.median(s2) + df * s2) / (d0 + df)

class DS:
    """1 データセット（2 群）。E: 雑音（G × N）。effect[key]: 真の効果（G）。diff: 雑音の群間差（G × (1+B)、0 列目が元データ）。"""
    def __init__(self, rng, name, n1, n0, sd, lat, B, platform='rnaseq', species='mouse', arms=1):
        self.name, self.n1, self.n0, self.platform, self.species = name, n1, n0, platform, species
        E = S.noise(rng, sd, n1 + n0, lat); i1, i0 = np.arange(n1), np.arange(n1, n1 + n0)
        m1, m0 = E[:, i1].mean(1), E[:, i0].mean(1); df = n1 + n0 - 2
        s2 = (((E[:, i1] - m1[:, None]) ** 2).sum(1) + ((E[:, i0] - m0[:, None]) ** 2).sum(1)) / df
        if arms > 1:   # 第 7 版: 処理が arms 群（各 n1/arms）で対照を共有する。効果 = 処理群の平均の平均 − 対照。分散は群内でプールし、取り直しは群ごと
            na = n1 // arms; df = n1 + n0 - arms - 1; s2 = (sum(((E[:, j * na:(j + 1) * na] - E[:, j * na:(j + 1) * na].mean(1, keepdims=True)) ** 2).sum(1) for j in range(arms)) + ((E[:, i0] - m0[:, None]) ** 2).sum(1)) / df
        self.v = (shrink(s2, df) * (1 / n1 + 1 / n0)).astype(F)             # 効果の分散（重みに使う。再標本化でも固定）
        if arms > 1 and B: C1 = np.concatenate([np.ones((n1, 1)), np.concatenate([rng.multinomial(na, np.full(na, 1 / na), size=B).T for _ in range(arms)], 0)], 1).astype(F) / n1
        else: C1 = np.concatenate([np.ones((n1, 1)), rng.multinomial(n1, np.full(n1, 1 / n1), size=B).T], 1).astype(F) / n1 if B else np.ones((n1, 1), F) / n1
        C0 = np.concatenate([np.ones((n0, 1)), rng.multinomial(n0, np.full(n0, 1 / n0), size=B).T], 1).astype(F) / n0 if B else np.ones((n0, 1), F) / n0
        self.diff = E[:, i1] @ C1 - E[:, i0] @ C0; self.effect = {}
    def b(self, key): return self.effect[key][:, None].astype(F) + self.diff

def coef(b, v, ch, nh, vc, vn, se=False):
    """eiv の係数。b: G × B、v: G、ch・nh・vc・vn: G × B。戻り値は (π_c, π_n)（B）。se=True なら 0 列目の解析的な SE も返す。"""
    w = (1 / v)[:, None]; wc, wn = w * ch, w * nh
    a11, a12, a22 = (wc * ch).sum(0), (wc * nh).sum(0), (wn * nh).sum(0); m11, m22 = a11 - (w * vc).sum(0), a22 - (w * vn).sum(0)
    det = m11 * m22 - a12 ** 2; bad = (det <= 1e-9 * a11 * a22) | (m11 <= 0) | (m22 <= 0); det = np.where(bad, np.nan, det)
    c1, c2 = (wc * b).sum(0), (wn * b).sum(0); pc, pn = (m22 * c1 - a12 * c2) / det, (m11 * c2 - a12 * c1) / det
    if not se: return pc, pn
    r = b[:, 0] - pc[0] * ch[:, 0] - pn[0] * nh[:, 0]; w0 = w[:, 0]
    p1 = w0 * (ch[:, 0] * r + vc[:, 0] * pc[0]); p2 = w0 * (nh[:, 0] * r + vn[:, 0] * pn[0])
    s11, s12, s22 = (p1 * p1).sum(), (p1 * p2).sum(), (p2 * p2).sum(); d = det[0]; i11, i12, i22 = m22[0] / d, -a12[0] / d, m11[0] / d
    vcc = i11 * i11 * s11 + 2 * i11 * i12 * s12 + i12 * i12 * s22; vnn = i12 * i12 * s11 + 2 * i12 * i22 * s12 + i22 * i22 * s22
    return pc, pn, np.sqrt(max(vcc, 0)), np.sqrt(max(vnn, 0))

VC_MODE = 'plain'
def mean_var(arrs):
    """K 個（G × B）の平均と、平均の誤差分散（標本分散 ÷ K）。
    VC_MODE = 'scaled' のときは、各グループの効果を平均に回帰した傾き s_k を掛けた s_k·平均 からの残差で分散を作る
    （グループごとの係数 a_k の違いを「誤差」に数えないため。第 6 版の区間の確認のあとに足した）。"""
    K = len(arrs); m = sum(arrs) / K
    if K == 1: return m, np.zeros_like(m)
    if VC_MODE == 'scaled':
        mm = (m * m).sum(0); ss = sum((a - ((a * m).sum(0) / mm) * m) ** 2 for a in arrs) / (K - 1)
    else: ss = sum((a - m) ** 2 for a in arrs) / (K - 1)
    return m, ss / K

def generate(rng, cfg, cond):
    G, B = cfg['n_genes'], cfg['n_boot']; NZ = cfg['noise']; comp_arr = cfg['array_compression']; L = cond['effect']; sp = cfg['sparsity']
    rho, lat, aSD, uSD, vmult, K, plat, pih, cons = (cond[k] for k in ('rho', 'latent', 'a_sd', 'specific', 'var_mult', 'n_groups', 'platform', 'pi_h', 'conserved'))
    sdof = lambda key: np.sqrt(vmult) * np.exp(rng.normal(NZ[key]['meanlog'], NZ[key]['sdlog'], G))
    c, n = S.loadings(rng, G, rho, sp, L)
    spec = lambda sd=1.0: (rng.standard_normal(G) * (rng.random(G) < sp) * L * sd)
    comp = lambda d: comp_arr if (d['platform'] == 'array' and plat == 'ledger') else 1.0
    noisekey = lambda d: d['noise'] if plat == 'ledger' else ('mouse_rnaseq' if d.get('species', 'mouse') == 'mouse' else 'human_rnaseq')
    bm, bn_ = cfg['truth']['b_mito'], cfg['truth']['pi_n']
    groups = []
    for g in cfg['mito_groups'][:K]:
        a = float(np.clip(1 + aSD * rng.standard_normal(), 0.1, None)); u = spec(uSD); uB = spec(np.sqrt(uSD ** 2 + 1)); dss = []
        for d in g['datasets']:
            x = DS(rng, d['name'], d['n_case'], d['n_ctrl'], sdof(noisekey(d)), lat, B, d['platform']); k = comp(d); v = spec(uSD / 2)
            x.sig = {'A': k * (a * c + bm * n), 'B': k * (bm * n), 'C': k * (a * c + bm * n)}                    # 固有の変動を除いた部分（真値の計算用）
            x.effect = {'A': x.sig['A'] + k * (u + v), 'B': x.sig['B'] + k * (uB + v), 'C': x.sig['C'] + k * (u + v)}; dss.append(x)
        groups.append(dict(name=g['name'], ds=dss))
    nonp = []
    for d in cfg['non_primary']:
        x = DS(rng, d['name'], d['n_case'], d['n_ctrl'], sdof(noisekey(d)), lat, B, d['platform']); m = spec(uSD)
        x.sig = {'A': n, 'B': n, 'C': n + c}; x.effect = {w: x.sig[w] + m for w in WORLDS}; nonp.append(x)
    keep = rng.random(G) < cons; ch_, nh_ = c * keep, n * keep; T = {}
    def target(key, d, scen, species='human'):
        x = DS(rng, d['name'], d.get('n_case', d.get('n_mito')), d.get('n_ctrl', d.get('n_dys')), sdof(noisekey(dict(d, species=species))), lat, B, d.get('platform', 'array'), species)
        k = comp(dict(platform=d.get('platform', 'array'))); cc, nn = (ch_, nh_) if species == 'human' else (c, n); m = spec(uSD)
        x.sig = {s: k * (a * cc + b_ * nn) for s, (a, b_) in scen.items()}; x.effect = {s: x.sig[s] + k * m for s in scen}; T.setdefault(key, []).append(x)
    V = cfg['targets']
    for d in V['human_mito']: target('hm', d, {'A': (pih, bm), 'A0': (0.0, bm)})
    for d in V['human_dystrophy']: target('hd', d, {'A': (0.0, bn_), 'A0': (0.0, 0.0)})
    d = V['human_internal']; x = DS(rng, d['name'], d['n_mito'], d['n_dys'], sdof(noisekey(dict(d, species='human'))), lat, B, 'array', 'human'); k = comp(dict(platform='array')); m1, m0 = spec(uSD), spec(uSD)
    x.sig = {'A': k * (pih * ch_ + (bm - bn_) * nh_), 'A0': k * ((bm - bn_) * nh_)}; x.effect = {s: x.sig[s] + k * (m1 - m0) for s in x.sig}; T['ic'] = [x]
    amyo = cond.get('a_myotube', cfg['truth']['a_myotube']); d = V['myotube']
    if d.get('arms', 1) > 1:   # 第 7 版: 阻害剤 arms 種（各 n_per_arm）対 共有の対照。統合 = arms 個の対比の効果の平均を 1 つの効果として当てる。細胞に共通の固有の変動 m と、阻害剤ごとの変動（半分の大きさ）の平均
        x = DS(rng, d['name'], d['arms'] * d['n_per_arm'], d['n_ctrl'], sdof(noisekey(dict(d, species='mouse'))), lat, B, d.get('platform', 'rnaseq'), 'mouse', arms=d['arms']); m = spec(uSD) + sum(spec(uSD / 2) for _ in range(d['arms'])) / d['arms']
        x.sig = {'A': amyo * c, 'A0': 0.0 * c}; x.effect = {s: x.sig[s] + m for s in x.sig}; T['myo'] = [x]
    else: target('myo', d, {'A': (amyo, 0.0), 'A0': (0.0, 0.0)}, 'mouse')
    target('ex', V['exercise'], dict({'A': (0.0, 0.0)}, **{f'E{int(round(a * 10))}': (a, 0.0) for a in cfg.get('exercise_alt', [])}), 'mouse')
    return dict(groups=groups, nonp=nonp, T=T, c=c, n=n, G=G)

def truth(sig_t, sig_c, sig_n):
    X = np.column_stack([sig_c, sig_n]); return np.linalg.lstsq(X, sig_t, rcond=None)[0]

def one_rep(rng, cfg, cond):
    global VC_MODE; VC_MODE = cfg.get('vc_mode', 'plain')
    R = generate(rng, cfg, cond); groups, nonp, T = R['groups'], R['nonp'], R['T']; K = len(groups); out = {}; t0 = time.time()
    gb = lambda g, w: sum(x.b(w) for x in g['ds']) / len(g['ds']); gs = lambda g, w: sum(x.sig[w] for x in g['ds']) / len(g['ds'])
    est = {}
    def record(tag, pc, pn, tr, se=None):
        est[tag] = dict(pc=pc, pn=pn, tr=tr, se=se)
    WL = tuple(cfg.get('worlds', WORLDS))
    for w in WL:
        GB = [gb(g, w) for g in groups]; GS = [gs(g, w) for g in groups]; NB = [x.b(w) for x in nonp]; NS = [x.sig[w] for x in nonp]
        nh, vn = mean_var(NB); nsig = sum(NS) / len(NS); ch, vc = mean_var(GB); csig = sum(GS) / K
        out[f'rel_c_{w}'] = float(1 - vc[:, 0].mean() / (ch[:, 0] ** 2).mean())   # ĉ の分散のうち、誤差でない部分の割合（信頼性）
        out[f'rel_n_{w}'] = float(1 - vn[:, 0].mean() / (nh[:, 0] ** 2).mean())   # 第 10 版で足した診断（n̂ の信頼性）。乱数は使わない
        if w == 'A': out['corr_cn_hat'] = float(np.corrcoef(ch[:, 0], nh[:, 0])[0, 1]); spf = []
        if w == 'A':
            out['corr_c'] = float(np.corrcoef(ch[:, 0], csig)[0, 1]); loo = [mean_var([GB[j] for j in range(K) if j != k])[0][:, 0] for k in range(K)]
            out['corr_loo_pairs'] = float(np.mean([np.corrcoef(loo[i], loo[j])[0, 1] for i in range(K) for j in range(i)]))
        if w == 'B':
            loo = [mean_var([GB[j] for j in range(K) if j != k])[0][:, 0] for k in range(K)]; out['corr_loo_pairs_B'] = float(np.mean([np.corrcoef(loo[i], loo[j])[0, 1] for i in range(K) for j in range(i)]))
        # 1 つ抜き（ミト）
        for k, g in enumerate(groups):
            tr_idx = [j for j in range(K) if j != k]; chk, vck = mean_var([GB[j] for j in tr_idx]); cs = sum(GS[j] for j in tr_idx) / (K - 1)
            for x in g['ds']:
                pc, pn, s1, s2 = coef(x.b(w), x.v, chk, nh, vck, vn, se=True); record((w, 'loo_m', k, x.name), pc, pn, truth(x.effect[w], cs, nsig) if w != 'B' else np.zeros(2), (s1, s2))
                if w == 'A':   # 第 10 版で足した診断: モデル固有の変動の割合（事前登録 17 節の V7 と同じ式）
                    b0 = x.b(w)[:, 0]; r0 = b0 - pc[0] * chk[:, 0] - pn[0] * nh[:, 0]; w0 = 1 / x.v; spf.append(float(((w0 * r0 * r0).sum() - len(r0)) / ((w0 * b0 * b0).sum() - len(r0))))
        # 1 つ抜き（非ミト）
        if w in ('A', 'C') and not cfg.get('skip_loo_n'):
            for j, x in enumerate(nonp):
                rest = [NB[i] for i in range(len(nonp)) if i != j]; nhj, vnj = mean_var(rest); ns = sum(NS[i] for i in range(len(nonp)) if i != j) / (len(nonp) - 1)
                pc, pn, s1, s2 = coef(x.b(w), x.v, ch, nhj, vc, vnj, se=True); record((w, 'loo_n', j, x.name), pc, pn, truth(x.effect[w], csig, ns), (s1, s2))
        # 対象データ（全グループで推定）
        if w in ('A', 'B'):
            for key, xs in T.items():
                for x in xs:
                    for s in x.effect:
                        if w == 'B' and not (key == 'hm' and s == 'A0'): continue
                        pc, pn, s1, s2 = coef(x.b(s), x.v, ch, nh, vc, vn, se=True); record((w, key, s, x.name), pc, pn, truth(x.effect[s], csig, nsig) if w != 'B' else np.zeros(2), (s1, s2))
    # ---- 統合と判定
    def pooled(tags, which='pc', groups_of=None):
        if groups_of is None: arr = sum(est[t][which] for t in tags) / len(tags); tr = np.mean([est[t]['tr'][0 if which == 'pc' else 1] for t in tags]); se = np.sqrt(sum(est[t]['se'][0 if which == 'pc' else 1] ** 2 for t in tags)) / len(tags)
        else:
            ks = sorted(set(groups_of.values())); arr = sum(sum(est[t][which] for t in tags if groups_of[t] == k) / sum(groups_of[t] == k for t in tags) for k in ks) / len(ks)
            tr = np.mean([np.mean([est[t]['tr'][0] for t in tags if groups_of[t] == k]) for k in ks]); se = np.sqrt(sum(sum(est[t]['se'][0] ** 2 for t in tags if groups_of[t] == k) / sum(groups_of[t] == k for t in tags) ** 2 for k in ks)) / len(ks)
        return arr, tr, se
    def summarize(name, arr, tr, se, null=None):
        pt = arr[0]; bs = arr[1:]; ok = np.isfinite(bs); fail = 1 - ok.mean() if len(bs) else np.nan
        # 係数が計算できなかった取り直し（補正後の分母が 0 以下）は、下限では -inf、上限では +inf として数える（2.5% を超えて失敗すれば区間は無限になり、判定は「言えない」）
        if len(bs): lo = np.percentile(np.where(ok, bs, -np.inf), 2.5, method='lower'); hi = np.percentile(np.where(ok, bs, np.inf), 97.5, method='higher'); med = np.median(bs[ok]) if ok.any() else np.nan
        else: lo = hi = med = np.nan
        if not np.isfinite(pt): lo, hi = -np.inf, np.inf
        alo, ahi = pt - 1.96 * se, pt + 1.96 * se
        out[f'{name}_est'] = float(pt); out[f'{name}_truth'] = float(tr); out[f'{name}_boot_lo'] = float(lo); out[f'{name}_boot_hi'] = float(hi); out[f'{name}_an_lo'] = float(alo); out[f'{name}_an_hi'] = float(ahi); out[f'{name}_boot_fail'] = float(fail); out[f'{name}_boot_med'] = float(med)
    for w in WL:
        tags = [t for t in est if t[0] == w and t[1] == 'loo_m']; summarize(f'loo_m_{w}', *pooled(tags, groups_of={t: t[2] for t in tags}))
        if w == 'A': gk = [pooled([t for t in tags if t[2] == k])[0][0] for k in range(K)]; out['loo_sd'] = float(np.std(gk, ddof=1)) if np.all(np.isfinite(gk)) else float('nan'); out['spec_frac'] = float(np.mean(spf))
        for k in range(K):
            tk = [t for t in tags if t[2] == k]; summarize(f'loo_m{k}_{w}', *pooled(tk))
    for w in [w for w in ('A', 'C') if w in WL and not cfg.get('skip_loo_n')]:
        tags = [t for t in est if t[0] == w and t[1] == 'loo_n']; an, tn, sn = pooled(tags); summarize(f'loo_n_{w}', an, tn, sn)
        tm = [t for t in est if t[0] == w and t[1] == 'loo_m']; am, tmm, sm = pooled(tm, groups_of={t: t[2] for t in tm}); summarize(f'spec_m_{w}', am - an, tmm - tn, np.sqrt(sm ** 2 + sn ** 2))
    for s in ('A', 'A0'):
        tags = [t for t in est if t[:3] == ('A', 'hm', s)]; summarize(f'hm_{s}', *pooled(tags)); summarize(f'hm_no18715_{s}', *pooled(tags[:2])); summarize(f'hm1_{s}', *pooled(tags[1:2]))
        summarize(f'ic_{s}', *pooled([t for t in est if t[:3] == ('A', 'ic', s)])); summarize(f'myo_{s}', *pooled([t for t in est if t[:3] == ('A', 'myo', s)]))
        summarize(f'hdn_{s}', *pooled([t for t in est if t[:3] == ('A', 'hd', s)], 'pn'))
    summarize('hm_B', *pooled([t for t in est if t[:3] == ('B', 'hm', 'A0')])); summarize('ex_A', *pooled([t for t in est if t[:3] == ('A', 'ex', 'A')]))
    for a in cfg.get('exercise_alt', []): s = f'E{int(round(a * 10))}'; summarize(f'ex_{s}', *pooled([t for t in est if t[:3] == ('A', 'ex', s)]))
    out['sec'] = time.time() - t0
    if cfg.get('bayes'):
        import loo_bayes; t1 = time.time(); out.update(loo_bayes.run(R, cfg)); out['sec_bayes'] = time.time() - t1
    return out

def aggregate(rows, cond):
    r = dict(cond); r['reps_ok'] = len(rows); A = lambda k: np.array([x.get(k, np.nan) for x in rows], float)
    names = sorted({k[:-4] for k in rows[0] if k.endswith('_est') and not k.startswith('bayes_')}); J = {}
    for nm in names:
        est, tr = A(nm + '_est'), A(nm + '_truth')
        blo, bhi, alo, ahi = A(nm + '_boot_lo'), A(nm + '_boot_hi'), A(nm + '_an_lo'), A(nm + '_an_hi')
        # comb: 再標本化の区間（個体の取り直しによる誤差）と解析的な区間（遺伝子ごとのばらつき＝モデル固有の変動を含む）を、中心からの幅の 2 乗和で合わせたもの
        with np.errstate(invalid='ignore'): clo = est - np.sqrt((est - blo) ** 2 + (est - alo) ** 2); chi = est + np.sqrt((bhi - est) ** 2 + (ahi - est) ** 2)
        clo = np.where(np.isnan(clo), -np.inf, clo); chi = np.where(np.isnan(chi), np.inf, chi)
        for m, (lo, hi) in (('boot', (blo, bhi)), ('an', (alo, ahi)), ('comb', (clo, chi))):
            ok = ~np.isnan(lo) & ~np.isnan(hi)
            if ok.sum() == 0: continue
            J[(nm, m)] = (lo, hi, ok)
            if nm.startswith('ex_'): r[f'{nm}_{m}_lt03'] = float((hi < 0.3)[ok].mean())     # 予測 7: 上限 < 0.3
            if nm.startswith('ex_'): ge = ok & (tr >= 0.3); r[f'{nm}_{m}_lt03_truth_ge03'] = float((hi < 0.3)[ge].mean()) if ge.any() else float('nan'); r[f'{nm}_truth_ge03_frac'] = float(ge.mean())   # 真値（回帰で定義した値）が 0.3 以上の反復だけで見た「成立」の割合＝偽陽性
            r[f'{nm}_{m}_cover'] = float(((lo <= tr) & (tr <= hi))[ok].mean()); r[f'{nm}_{m}_pos'] = float((lo > 0)[ok].mean()); r[f'{nm}_{m}_neg'] = float((hi < 0)[ok].mean()); r[f'{nm}_{m}_width'] = float(np.median((hi - lo)[ok])); r[f'{nm}_{m}_inf'] = float((~np.isfinite(hi - lo))[ok].mean()); r[f'{nm}_{m}_na'] = float(1 - ok.mean())
        r[f'{nm}_truth'] = float(np.nanmean(tr)); r[f'{nm}_est_mean'] = float(np.nanmean(est)); r[f'{nm}_est_median'] = float(np.nanmedian(est)); r[f'{nm}_boot_fail'] = float(np.nanmean(A(nm + '_boot_fail'))); r[f'{nm}_boot_shift'] = float(np.nanmedian(A(nm + '_boot_med') - est))
    for k in ('corr_c', 'corr_loo_pairs', 'corr_loo_pairs_B', 'rel_c_A', 'rel_c_B', 'rel_c_C', 'rel_n_A', 'rel_n_B', 'corr_cn_hat', 'loo_sd', 'spec_frac', 'sec', 'sec_bayes'):
        if k in rows[0]: r[k] = float(np.nanmean(A(k)))
    for k in rows[0]:
        if k.startswith('bayes_'): r[k] = float(np.nanmean(A(k)))
    # 予測 1（第 7 版）: 抜いたグループごとに「下限 > 0」。成立したグループの数が 3 以上（rule3）、全部（rule4）
    for w in ('A', 'B'):
        ks = [k for k in range(9) if (f'loo_m{k}_{w}', 'comb') in J]
        for m in ('boot', 'an', 'comb'):
            if not ks: continue
            npos = sum((J[(f'loo_m{k}_{w}', m)][0] > 0).astype(int) for k in ks); r[f'p1_{w}_{m}_rule3'] = float((npos >= 3).mean()); r[f'p1_{w}_{m}_rule_all'] = float((npos == len(ks)).mean()); r[f'p1_{w}_{m}_npos_mean'] = float(npos.mean())
    # 予測 2（付帯条件つき）: 統合の下限 > 0、かつ GSE18715 を除いても推定値の向きが同じ
    for s in ('A', 'A0'):
        if (f'hm_{s}', 'comb') in J: r[f'p2_{s}_comb_pos_and_sign'] = float(((J[(f'hm_{s}', 'comb')][0] > 0) & (A(f'hm_no18715_{s}_est') > 0)).mean())
    # 予測 2 の付帯条件: GSE18715 を除いても向きが同じ
    r['hm_A_sign_same_no18715'] = float(np.mean(np.sign(A('hm_A_est')) == np.sign(A('hm_no18715_A_est'))))
    return r

def conditions(cfg):
    g = cfg['grid']; conds = []
    if g.get('file'):   # 第 7 版: 先に書き出した条件の表（TSV）をそのまま使う
        import csv
        fp = g['file'] if os.path.isabs(g['file']) else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', g['file']); out = []
        for row in csv.DictReader(open(fp), delimiter='\t'):
            out.append({k: (int(v) if k in ('cond', 'n_groups') else v if k == 'platform' else float(v)) for k, v in row.items()})
        return out
    for blk in g['blocks']:
        keys = list(blk); conds += [dict(zip(keys, v)) for v in itertools.product(*[blk[k] for k in keys])]
    if g.get('sample'):
        rng = np.random.default_rng(g['sample_seed']); idx = rng.choice(len(conds), g['sample'], replace=False); conds = [conds[i] for i in sorted(idx)]
    seen = []; [seen.append(c) for c in conds if c not in seen]
    return [dict(c, cond=i) for i, c in enumerate(seen)]

def run_condition(args):
    cfg, cond = args; ss = np.random.SeedSequence([cfg['seed'], cond['cond']]); rows = []
    for child in ss.spawn(cfg['reps']):
        try: rows.append(one_rep(np.random.default_rng(child), cfg, cond))
        except Exception as e: sys.stderr.write(f"cond {cond['cond']}: {type(e).__name__}: {e}\n")
    return aggregate(rows, cond)

def main():
    cfg = yaml.safe_load(open(sys.argv[1])); base = sys.argv[2]; workers = int(sys.argv[3]) if len(sys.argv) > 3 else 1; conds = conditions(cfg); t0 = time.time()
    import multiprocessing as mp, csv
    done = {}
    if os.path.exists(base + '.tsv'):
        for r in csv.DictReader(open(base + '.tsv'), delimiter='\t'): done[int(r['cond'])] = r
    todo = [c for c in conds if c['cond'] not in done]; print(len(conds), 'conditions,', len(todo), 'to run', flush=True)
    fh = None; wr = None
    with mp.get_context('spawn').Pool(workers) as pool:
        for i, r in enumerate(pool.imap_unordered(run_condition, [(cfg, c) for c in todo])):
            if wr is None:
                new = not os.path.exists(base + '.tsv'); fh = open(base + '.tsv', 'a', newline='')
                cols = list(csv.DictReader(open(base + '.tsv'), delimiter='\t').fieldnames) if not new else list(r); wr = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore')
                if new: wr.writeheader()
            wr.writerow({k: (f'{v:.4f}' if isinstance(v, float) else v) for k, v in r.items()}); fh.flush(); print(f'{i + 1}/{len(todo)} conditions, {time.time() - t0:.0f} s', flush=True)
    json.dump(dict(n_conditions=len(conds), reps=cfg['reps'], workers=workers, wall_sec=time.time() - t0), open(base + '.timing.json', 'w'))

if __name__ == '__main__': main()
