#!/usr/bin/env python3
"""区間の出し方の比較（指示書 第 5 版の 1）。生成モデルは simulate_v2.py と同じ。係数の点推定は eiv2。

比べる方法:
  (a) boot  : 個体の再標本化（boot2 は、取り直しで d̂ の誤差が 2 層になる分を補正した版）。推定用（2×2 の各セル、mdx、除神経の各群）と対象データ（各群）を同時に取り直し、
              成分の推定から係数までを通して B 回繰り返す。区間は percentile / basic / normal の 3 通り。
  (b) perm  : 対象データのサンプルラベルの並べ替え（推定用データは固定、重みも固定）。片側 p < 0.025 で判定。
              帰無仮説は予測ごとに違う（DESIGN.md 17 節）。予測 3 のマウス（別々のデータの差）には使えない。
  (c) bayes : 要約統計量を入力にした階層モデル。遺伝子ごとの負荷量 (d, n) を解析的に積分した周辺尤度を使い、
              事後分布はラプラス近似（事後最頻値とヘッセ行列）。負荷量の事前分布を 2 通り（正規 / スパイクとスラブ）。
  参考      : analytic（eiv2 のサンドイッチ分散。本番で被覆率が足りなかったもの）

使い方: OMP_NUM_THREADS=1 env/venv/bin/python sim/interval_methods.py sim/config_intervals.yaml sim/results_v2/intervals 8
"""
import os, sys, time, json
os.environ.setdefault('XLA_FLAGS', '--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1')
os.environ.setdefault('JAX_ENABLE_X64', '1')
import numpy as np, yaml
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate_v2 as S

F = np.float32
# ---------------------------------------------------------------- 生成（個体レベルのデータを残す）
def generate(rng, cfg, cond):
    rho, effect, cells, pid, contam, conserved, lat = (cond[k] for k in ('rho', 'effect', 'twobytwo', 'pi_d', 'contamination', 'conserved', 'latent'))
    G = cfg['n_genes']; NZ = cfg['noise']; pin = cfg['truth']['pi_n']; comp_arr = cfg['array_compression']
    sdof = lambda key: np.exp(rng.normal(NZ[key]['meanlog'], NZ[key]['sdlog'], G))
    d, n = S.loadings(rng, G, rho, cfg['sparsity'], effect)
    spec = lambda: rng.standard_normal(G) * (rng.random(G) < cfg['sparsity']) * effect
    sexeff = np.where(rng.random(G) < 0.05, rng.normal(0, cfg['sex_effect_sd'], G), 0.0)
    alpha = pin * n + contam * spec()
    C = np.repeat([0, 0, 1, 1], cells); D = np.repeat([0, 1, 0, 1], cells); Sx = np.concatenate([np.arange(c) % 2 for c in cells])
    X = np.column_stack([np.ones(len(C)), C, D, C * D, Sx]).astype(float)
    Y22 = (np.outer(alpha + d, C) + np.outer(-d, C * D) + np.outer(sexeff, Sx) + S.noise(rng, sdof('mouse_2x2'), len(C), lat)).astype(F)
    cellid = np.repeat(np.arange(4), cells)
    inj = []
    for i in cfg['estimation']['injuries']:
        N1, N0 = i['n_case'], i['n_ctrl']; eff = i['strength'] * n + cfg['estimation']['injury_specific_sd'] * spec()
        Y = S.noise(rng, sdof(i['noise']), N1 + N0, lat); Y[:, :N1] += eff[:, None].astype(F)
        inj.append(dict(Y=Y, grp=np.repeat([1, 0], [N1, N0])))
    keepH = rng.random(G) < conserved; Xt = np.column_stack([d, n])
    truth = lambda tb: np.linalg.lstsq(Xt, tb, rcond=None)[0]
    def eff_of(species, platform, pd_, pn_):
        comp = comp_arr if platform == 'array' else 1.0; dv, nv = (d * keepH, n * keepH) if species == 'human' else (d, n)
        return comp * (pd_ * dv + pn_ * nv + contam * spec())
    T = []; V = cfg['validation']
    def two(spec_ds, group, scen):
        N1, N0 = spec_ds['n_case'], spec_ds['n_ctrl']; E = S.noise(rng, sdof(spec_ds['noise']), N1 + N0, lat)
        base = eff_of(spec_ds['species'], spec_ds['platform'], 1.0, 0.0), eff_of(spec_ds['species'], spec_ds['platform'], 0.0, 1.0)
        m = eff_of(spec_ds['species'], spec_ds['platform'], 0.0, 0.0)          # モデル固有の部分
        comp = comp_arr if spec_ds['platform'] == 'array' else 1.0; dv, nv = (d * keepH, n * keepH) if spec_ds['species'] == 'human' else (d, n)
        eff = {k: comp * (a * dv + b_ * nv) + m for k, (a, b_) in scen.items()}
        T.append(dict(name=spec_ds['name'], group=group, kind='two', E=E, grp=np.repeat([1, 0], [N1, N0]), eff=eff, truth={k: truth(v) for k, v in eff.items()}))
    for s in V['mouse_mito']: two(s, 'mm', {'A': (pid, pin), 'B': (0.0, pin)})
    sh = V['mouse_mito_shared']; K, m_ = sh['n_strains'], sh['n_per_group']; E = S.noise(rng, sdof(sh['noise']), (K + 1) * m_, lat)
    effs = [{'A': pid * d + pin * n + (ms := contam * spec()), 'B': 0.0 * d + pin * n + ms} for _ in range(K)]
    T.append(dict(name=sh['name'], group='mm', kind='shared', E=E, grp=np.repeat(np.arange(K + 1), m_), K=K, eff=effs, truth=[{k: truth(v) for k, v in e.items()} for e in effs]))   # 群 0 が共有の対照
    two(V['mouse_non_primary'], 'c26', {'A': (0.0, pin), 'B': (pid, pin)})
    for s in V['human_mito']: two(s, 'hm', {'A': (pid, pin), 'B': (0.0, pin)})
    for s in V['human_dystrophy']: two(s, 'hd', {'A': (0.0, pin), 'B': (0.0, 0.0)})
    ic = V['human_internal']; N1, N0 = ic['n_mito'], ic['n_dys']; E = S.noise(rng, sdof(ic['noise']), N1 + N0, lat); dv, nv = d * keepH, n * keepH
    m1, m0 = contam * spec(), contam * spec()
    eff = {'A': comp_arr * ((pid * dv + pin * nv + m1) - (0.0 * dv + pin * nv + m0)), 'B': comp_arr * ((pid * dv + pin * nv + m1) - (pid * dv + pin * nv + m0))}
    T.append(dict(name=ic['name'], group='ic', kind='two', E=E, grp=np.repeat([1, 0], [N1, N0]), eff=eff, truth={k: truth(v) for k, v in eff.items()}))
    return dict(Y22=Y22, X=X, cellid=cellid, inj=inj, T=T, G=G)

# ---------------------------------------------------------------- 個数ベクトル（再標本化）での統計量
def counts(rng, grp, B):
    """群ごとに個体を復元抽出したときの、個体ごとの回数（N × B）。B = 0 なら元データ（全部 1）。"""
    if B == 0: return np.ones((len(grp), 1), F)
    C = np.zeros((len(grp), B), F)
    for g in np.unique(grp):
        idx = np.where(grp == g)[0]; C[idx] = rng.multinomial(len(idx), np.full(len(idx), 1 / len(idx)), size=B).T
    return C

def shrink(s2, df, d0=4.0): return (d0 * np.median(s2, axis=0, keepdims=True) + df * s2) / (d0 + df)

def group_ms(E, E2, C, rows):
    n = len(rows); m = E[:, rows] @ C[rows] / n; return m, np.maximum(E2[:, rows] @ C[rows] - n * m * m, 0), n

def two_stats(E, E2, grp, C, g1=1, g0=0):
    m1, ss1, n1 = group_ms(E, E2, C, np.where(grp == g1)[0]); m0, ss0, n0 = group_ms(E, E2, C, np.where(grp == g0)[0]); df = n1 + n0 - 2
    return m1 - m0, shrink((ss1 + ss0) / df, df) * (1 / n1 + 1 / n0)

def fit22(Y, Y2, X, C):
    """2×2＋性別の回帰を、個数の重みつきで。交互作用の係数と分散（G × B）。"""
    N, p = X.shape; B = C.shape[1]; Z = np.stack([Y @ (C * X[:, k:k + 1]) for k in range(p)], 1)       # G × p × B
    yy = Y2 @ C; gam = np.empty((Y.shape[0], B), F); var = np.empty_like(gam); df = N - p
    for b in range(B):
        XtX = (X * C[:, b:b + 1]).T @ X; inv = np.linalg.pinv(XtX); beta = Z[:, :, b] @ inv
        rss = np.maximum(yy[:, b] - (beta * Z[:, :, b]).sum(1), 0); gam[:, b] = beta[:, 3]; var[:, b] = shrink((rss / df)[:, None], df)[:, 0] * max(inv[3, 3], 0)
    return gam, var

def est_stats(R, C22, Cinj):
    Y2 = R['_Y22sq']; gh, vd = fit22(R['Y22'], Y2, R['X'], C22); bs, vs = [], []
    for i, C in zip(R['inj'], Cinj): b, v = two_stats(i['Y'], i['_sq'], i['grp'], C); bs.append(b); vs.append(v)
    nh = (bs[0] + bs[1]) / 2; vn2 = (vs[0] + vs[1]) / 4 + ((bs[0] - bs[1]) ** 2 - vs[0] - vs[1]) / 4
    return dict(dh=-gh, vd=vd, nh=nh, vn2=vn2, m=bs, v=vs)

def coef(b, v, e, want_h=False, vd_extra=None):
    """eiv2 の係数。b, v: G × B。e: est_stats の戻り値（G × B か G × 1）。"""
    w = 1 / v; dh, nh = e['dh'], e['nh']; wd, wn = w * dh, w * nh
    a11, a12, a22 = (wd * dh).sum(0), (wd * nh).sum(0), (wn * nh).sum(0); m11 = a11 - (w * (e['vd'] if vd_extra is None else e['vd'] + vd_extra)).sum(0); m22 = a22 - (w * e['vn2']).sum(0)
    det = m11 * m22 - a12 ** 2; bad = (det <= 1e-12 * a11 * a22) | (m11 <= 0) | (m22 <= 0); det = np.where(bad, np.nan, det)
    c1, c2 = (wd * b).sum(0), (wn * b).sum(0); pd_, pn_ = (m22 * c1 - a12 * c2) / det, (m11 * c2 - a12 * c1) / det
    if want_h: return pd_, pn_, ((m22 * wd - a12 * wn) / det)[:, 0].astype(np.float64), ((m11 * wn - a12 * wd) / det)[:, 0].astype(np.float64)
    return pd_, pn_

# ---------------------------------------------------------------- (c) 階層モデル（周辺尤度＋ラプラス近似）
_BAYES = {}
def bayes_setup(O_t, Rm, tau_index, prior):
    import jax, jax.numpy as jnp
    jax.config.update('jax_enable_x64', True)
    n_tau = int(tau_index.max()) + 1; Rm = jnp.asarray(Rm); tau_index = jnp.asarray(tau_index); nmix = 3 if prior == 'spikeslab' else 0
    sizes = dict(pi=2 * O_t, ltau=n_tau, lom=2, lsd=2, zr=1, lg=nmix); off = np.cumsum([0] + list(sizes.values()))
    sl = {k: slice(off[i], off[i + 1]) for i, k in enumerate(sizes)}
    def nlp(th, y, Dbase):
        Pi = th[sl['pi']].reshape(O_t, 2); tau = jnp.exp(th[sl['ltau']]); om = jnp.exp(th[sl['lom']]); sd = jnp.exp(th[sl['lsd']]); rho = jnp.tanh(th[sl['zr']][0])
        Lam = jnp.concatenate([jnp.array([[1.0, 0.0], [0.0, 1.0], [0.0, 1.0]]), Rm @ Pi], 0)                  # O × 2
        Dg = Dbase + jnp.concatenate([jnp.zeros(1), om ** 2, tau[tau_index] ** 2])[None, :]
        iD = 1 / Dg; A11 = iD @ (Lam[:, 0] ** 2); A12 = iD @ (Lam[:, 0] * Lam[:, 1]); A22 = iD @ (Lam[:, 1] ** 2)
        yi = y * iD; v1 = yi @ Lam[:, 0]; v2 = yi @ Lam[:, 1]; base = -0.5 * (jnp.log(Dg).sum(1) + (y * yi).sum(1))
        def comp(s11, s12, s22):
            M11 = 1 + A11 * s11 + A12 * s12; M12 = A11 * s12 + A12 * s22; M21 = A12 * s11 + A22 * s12; M22 = 1 + A12 * s12 + A22 * s22; det = M11 * M22 - M12 * M21
            N11 = (s11 * M22 - s12 * M21) / det; N12 = (s12 * M11 - s11 * M12) / det; N22 = (s22 * M11 - s12 * M12) / det
            return base - 0.5 * jnp.log(det) + 0.5 * (N11 * v1 * v1 + 2 * N12 * v1 * v2 + N22 * v2 * v2)
        full = comp(sd[0] ** 2, rho * sd[0] * sd[1], sd[1] ** 2)
        if prior == 'spikeslab':
            lw = jax.nn.log_softmax(jnp.concatenate([jnp.zeros(1), th[sl['lg']]]))
            ll = jax.scipy.special.logsumexp(jnp.stack([lw[0] + base, lw[1] + comp(sd[0] ** 2, 0.0, 0.0), lw[2] + comp(0.0, 0.0, sd[1] ** 2), lw[3] + full]), axis=0).sum()
            lp = lw.sum()
        else: ll = full.sum(); lp = 0.0
        lp = lp - 0.5 * (Pi ** 2).sum() / 4 + (-tau ** 2 / 0.5 + jnp.log(tau)).sum() + (-om ** 2 / 2 + jnp.log(om)).sum() + (-sd ** 2 / 8 + jnp.log(sd)).sum() + jnp.log1p(-rho ** 2)
        return -(ll + lp)
    return dict(vg=jax.jit(jax.value_and_grad(nlp)), hess=jax.jit(jax.hessian(nlp)), sl=sl, size=int(off[-1]), nmix=nmix)

def bayes_fit(prior, y, Dbase, Rm, tau_index, pi0, sd0):
    """戻り値: Pi の事後平均（O_t × 2）と、Pi の事後共分散（2·O_t 次元、行優先）。失敗したら None。"""
    from scipy.optimize import minimize
    key = (prior, y.shape, Rm.shape)
    if key not in _BAYES: _BAYES[key] = bayes_setup(Rm.shape[0], Rm, tau_index, prior)
    Bm = _BAYES[key]; sl = Bm['sl']; th0 = np.zeros(Bm['size']); th0[sl['pi']] = np.nan_to_num(pi0).ravel(); th0[sl['ltau']] = np.log(0.1); th0[sl['lom']] = np.log(0.3)
    th0[sl['lsd']] = np.log(np.maximum(sd0, 0.05) / (np.sqrt(0.1) if prior == 'spikeslab' else 1.0))
    if Bm['nmix']: th0[sl['lg']] = np.log([0.09 / 0.81, 0.09 / 0.81, 0.02 / 0.81])
    f = lambda t: tuple(np.asarray(a, float) for a in Bm['vg'](t, y, Dbase))
    r = minimize(f, th0, jac=True, method='L-BFGS-B', options=dict(maxiter=400, maxfun=600))
    H = np.asarray(Bm['hess'](r.x, y, Dbase)); H = (H + H.T) / 2
    try:
        cov = np.linalg.inv(H + 1e-8 * np.eye(len(H)))
        if not np.all(np.isfinite(cov)) or np.any(np.diag(cov)[sl['pi']] <= 0): return None
    except np.linalg.LinAlgError: return None
    return r.x[sl['pi']].reshape(-1, 2), cov[sl['pi'], sl['pi']]

# ---------------------------------------------------------------- 1 反復
def one_rep(rng, cfg, cond):
    R = generate(rng, cfg, cond); B = cfg['n_boot']; P = cfg['n_perm']; out = {}; tm = {}
    R['_Y22sq'] = R['Y22'] ** 2
    for i in R['inj']: i['_sq'] = i['Y'] ** 2
    for t in R['T']: t['_sq'] = t['E'] ** 2
    # 対象データを「単位」（係数 1 つ）に展開する
    units = []
    for ti, t in enumerate(R['T']):
        if t['kind'] == 'two': units.append(dict(t=ti, g1=1, g0=0, group=t['group'], eff=t['eff'], truth=t['truth'], name=t['name']))
        else:
            for k in range(t['K']): units.append(dict(t=ti, g1=k + 1, g0=0, group=t['group'], eff=t['eff'][k], truth=t['truth'][k], name=f"{t['name']}_{k}"))
    U = len(units); gi = lambda g: [i for i, u in enumerate(units) if u['group'] == g]
    mm, hm, hd, c26, ic = gi('mm'), gi('hm'), gi('hd'), gi('c26')[0], gi('ic')[0]; drop = hm[cfg['validation']['human_drop_index']]; hm_d = [i for i in hm if i != drop]
    m0, h1 = mm[0], hm[cfg['validation']['human_ref_index']]
    tr = {s: np.array([[u['truth'][s][0], u['truth'][s][1]] for u in units]) for s in 'AB'}
    # ---- 点推定（元データ）
    t0 = time.time(); e0 = est_stats(R, counts(rng, R['cellid'], 0), [counts(rng, i['grp'], 0) for i in R['inj']])
    th = {s: np.full((U, 2), np.nan) for s in 'AB'}; hD, hN, bE, vE = [], [], [], []
    for ui, u in enumerate(units):
        t = R['T'][u['t']]; b, v = two_stats(t['E'], t['_sq'], t['grp'], np.ones((len(t['grp']), 1), F), u['g1'], u['g0']); bE.append(b); vE.append(v)
        for s in 'AB':
            r = coef(b + u['eff'][s][:, None].astype(F), v, e0, want_h=(s == 'A')); th[s][ui] = r[0][0], r[1][0]
            if s == 'A': hD.append(r[2]); hN.append(r[3])
    if not np.all(np.isfinite(th['A'])) or not np.all(np.isfinite(th['B'])): return None
    tm['point'] = time.time() - t0
    def quantities(X_):
        """X_: {scen: 配列 (..., U, 2)} → 予測に使う量。"""
        q = {}
        for s in 'AB':
            x = X_[s]; q[f'mm_{s}'] = x[..., mm, 0].mean(-1); q[f'hm_{s}'] = x[..., hm, 0].mean(-1); q[f'hmdrop_{s}'] = x[..., hm_d, 0].mean(-1)
            q[f'hdn_{s}'] = x[..., hd, 1].mean(-1); q[f'ic_{s}'] = x[..., ic, 0]; q[f'm0_{s}'] = x[..., m0, 0]; q[f'h1_{s}'] = x[..., h1, 0]
            q[f'p3m_{s}'] = X_['A'][..., mm, 0].mean(-1) - x[..., c26, 0]
        return q
    q0 = quantities(th); qt = quantities(tr)
    def record(meth, lo, hi):
        """lo, hi: 量ごとの 95% 区間の端。"""
        o = out; o[f'{meth}_P1_alt'] = float(lo['mm_A'] > 0); o[f'{meth}_P1_null'] = float(lo['mm_B'] > 0)
        o[f'{meth}_P2_alt'] = float(lo['hm_A'] > 0 and q0['hmdrop_A'] > 0); o[f'{meth}_P2_null'] = float(lo['hm_B'] > 0 and q0['hmdrop_B'] > 0)
        o[f'{meth}_P3m_alt'] = float(lo['p3m_A'] > 0); o[f'{meth}_P3m_null'] = float(lo['p3m_B'] > 0)
        o[f'{meth}_P3h_alt'] = float(lo['ic_A'] > 0); o[f'{meth}_P3h_null'] = float(lo['ic_B'] > 0)
        o[f'{meth}_P5_alt'] = float(lo['hdn_A'] > 0); o[f'{meth}_P5_null'] = float(lo['hdn_B'] > 0)
        for k in ('mm_A', 'hm_A', 'ic_A', 'm0_A', 'h1_A', 'hdn_A', 'mm_B', 'hm_B'):
            o[f'{meth}_cover_{k}'] = float(lo[k] <= qt[k] <= hi[k]); o[f'{meth}_width_{k}'] = float(hi[k] - lo[k])
    for k in ('mm_A', 'hm_A', 'ic_A', 'm0_A'): out[f'ratio_{k}'] = float(q0[k] / qt[k])
    # ---- 参考: サンドイッチ分散（単位ごとの SE を独立として合成）
    se = {s: np.zeros((U, 2)) for s in 'AB'}
    for ui, u in enumerate(units):
        for s in 'AB':
            pr = S.project((bE[ui][:, 0] + u['eff'][s]).astype(float), np.sqrt(vE[ui][:, 0].astype(float)), e0['dh'][:, 0].astype(float), e0['nh'][:, 0].astype(float), e0['vd'][:, 0].astype(float), np.zeros(R['G']), e0['vn2'][:, 0].astype(float))['eiv2']
            se[s][ui] = pr[1], pr[3]
    def lin_se(V_):
        sd_ = {}
        for s in 'AB':
            v = V_[s] ** 2; sd_[f'mm_{s}'] = np.sqrt(v[mm, 0].sum()) / len(mm); sd_[f'hm_{s}'] = np.sqrt(v[hm, 0].sum()) / len(hm); sd_[f'hdn_{s}'] = np.sqrt(v[hd, 1].sum()) / len(hd)
            sd_[f'ic_{s}'] = np.sqrt(v[ic, 0]); sd_[f'm0_{s}'] = np.sqrt(v[m0, 0]); sd_[f'h1_{s}'] = np.sqrt(v[h1, 0]); sd_[f'p3m_{s}'] = np.sqrt(V_['A'][mm, 0].__pow__(2).sum() / len(mm) ** 2 + v[c26, 0])
        return sd_
    sd_ = lin_se(se); record('analytic', {k: q0[k] - 1.96 * sd_[k] for k in sd_}, {k: q0[k] + 1.96 * sd_[k] for k in sd_})
    # ---- (a) 再標本化
    if B > 0:
        t0 = time.time(); eb = est_stats(R, counts(rng, R['cellid'], B), [counts(rng, i['grp'], B) for i in R['inj']])
        thb = {s: np.full((B, U, 2), np.nan) for s in 'AB'}; thb2 = {s: np.full((B, U, 2), np.nan) for s in 'AB'}; Cb = {}
        for ui, u in enumerate(units):
            t = R['T'][u['t']]
            if u['t'] not in Cb: Cb[u['t']] = counts(rng, t['grp'], B)                       # 対照を共有する系統は、同じ取り直しを使う
            b, v = two_stats(t['E'], t['_sq'], t['grp'], Cb[u['t']], u['g1'], u['g0'])
            for s in 'AB':
                bb = b + u['eff'][s][:, None].astype(F); pd_, pn_ = coef(bb, v, eb); thb[s][:, ui, 0] = pd_; thb[s][:, ui, 1] = pn_
                pd_, pn_ = coef(bb, v, eb, vd_extra=e0['vd']); thb2[s][:, ui, 0] = pd_; thb2[s][:, ui, 1] = pn_      # boot2: d̂* の誤差は「元の誤差＋取り直しの誤差」の 2 層なので、元の分散も引く
        for tag, tb_ in (('boot', thb), ('boot2', thb2)):
            qb = quantities(tb_); out[f'{tag}_frac_failed'] = float(np.mean(~np.isfinite(qb['mm_A'] + qb['hm_A'] + qb['hdn_A'] + qb['ic_A'] + qb['p3m_B'])))
            lo, hi = {}, {}
            for k, x in qb.items():
                x = x[np.isfinite(x)]
                if len(x) < B / 2: lo[k] = hi[k] = np.nan; continue
                lo[k], hi[k] = np.percentile(x, [2.5, 97.5])
            record(f'{tag}_pct', lo, hi); record(f'{tag}_basic', {k: 2 * q0[k] - hi[k] for k in lo}, {k: 2 * q0[k] - lo[k] for k in lo})
            sdb = {k: np.nanstd(x, ddof=1) for k, x in qb.items()}; record(f'{tag}_norm', {k: q0[k] - 1.96 * sdb[k] for k in sdb}, {k: q0[k] + 1.96 * sdb[k] for k in sdb})
            for k in ('mm_A', 'hm_A'): out[f'{tag}_shift_{k}'] = float(np.nanmean(qb[k]) / q0[k])       # 取り直した推定値の平均 ÷ 元の推定値（1 より小さいと下にずれる）
        tm['boot'] = time.time() - t0
    # ---- (b) ラベルの並べ替え（重みと成分は固定。係数は b の線形関数なので、個体ごとの寄与 r の平均の差になる）
    t0 = time.time(); st = {s: np.zeros((P, U, 2)) for s in 'AB'}; perms = {}
    for ui, u in enumerate(units):
        t = R['T'][u['t']]; N = len(t['grp'])
        if u['t'] not in perms: perms[u['t']] = np.argsort(rng.random((P, N)), axis=1)      # 並べ替えたあとの位置 → 元の個体
        pm = perms[u['t']]; i1 = np.where(t['grp'] == u['g1'])[0]; i0 = np.where(t['grp'] == u['g0'])[0]
        for j, h in enumerate((hD[ui], hN[ui])):
            rE = h @ t['E'].astype(np.float64)
            for s in 'AB':
                r = rE.copy()
                if t['kind'] == 'two': r[t['grp'] == 1] += h @ u['eff'][s]
                else:
                    for k in range(t['K']): r[t['grp'] == k + 1] += h @ t['eff'][k][s]
                st[s][:, ui, j] = r[pm[:, i1]].mean(1) - r[pm[:, i0]].mean(1)
    qp = quantities(st); pv = {k: (1 + np.sum(qp[k] >= q0[k])) / (P + 1) for k in qp}
    for nm, k in (('P1', 'mm'), ('P3h', 'ic'), ('P5', 'hdn')): out[f'perm_{nm}_alt'] = float(pv[f'{k}_A'] < 0.025); out[f'perm_{nm}_null'] = float(pv[f'{k}_B'] < 0.025)
    out['perm_P2_alt'] = float(pv['hm_A'] < 0.025 and q0['hmdrop_A'] > 0); out['perm_P2_null'] = float(pv['hm_B'] < 0.025 and q0['hmdrop_B'] > 0)
    tm['perm'] = time.time() - t0
    # ---- (c) 階層モデル
    if cfg.get('bayes', True):
        Rm = np.eye(U); tau_index = np.arange(U); shared = [i for i, u in enumerate(units) if R['T'][u['t']]['kind'] == 'shared']
        K = len(shared); Q = np.zeros((K, K)); Q[0] = 1 / np.sqrt(K)
        for r_ in range(1, K): Q[r_, :r_] = 1 / np.sqrt(r_ * (r_ + 1)); Q[r_, r_] = -r_ / np.sqrt(r_ * (r_ + 1))      # ヘルメルト変換（直交）
        Rm[np.ix_(shared, shared)] = Q; tau_index[shared] = shared[0]; _, tau_index = np.unique(tau_index, return_inverse=True)
        tS = R['T'][units[shared[0]]['t']]; mper = int((tS['grp'] == 0).sum()); ss = sum(group_ms(tS['E'], tS['_sq'], np.ones((len(tS['grp']), 1), F), np.where(tS['grp'] == g)[0])[1] for g in range(K + 1))
        dfS = (K + 1) * (mper - 1); s2S = shrink(ss / dfS, dfS)[:, 0].astype(float)
        sd0 = np.sqrt(np.maximum([e0['dh'].var() - e0['vd'].mean(), e0['nh'].var() - e0['vn2'].mean()], 1e-4))
        for prior in cfg['bayes_priors']:
            t0 = time.time(); post = {}; cov = {}
            for s in 'AB':
                yT = np.column_stack([bE[ui][:, 0] + units[ui]['eff'][s] for ui in range(U)]).astype(float); DT = np.column_stack([vE[ui][:, 0] for ui in range(U)]).astype(float)
                yT[:, shared] = yT[:, shared] @ Q.T; DT[:, shared] = (s2S / mper)[:, None]; DT[:, shared[0]] = s2S / mper * (1 + K)
                y = np.column_stack([e0['dh'][:, 0], e0['m'][0][:, 0], e0['m'][1][:, 0], yT]).astype(float); Db = np.column_stack([e0['vd'][:, 0], e0['v'][0][:, 0], e0['v'][1][:, 0], DT]).astype(float)
                r = bayes_fit(prior, y, Db, Rm, tau_index, th[s], sd0)
                if r is None: break
                post[s], cov[s] = r
            name = 'bayes_' + prior; out[f'{name}_fail'] = float(len(post) < 2)
            if len(post) == 2:
                qm = quantities(post); lo, hi = {}, {}
                def a_vec(idx, col, wts=None):
                    a = np.zeros(2 * U); a[[2 * i + col for i in idx]] = (1 / len(idx)) if wts is None else wts; return a
                for s in 'AB':
                    Vc = cov[s]; A_ = {f'mm_{s}': a_vec(mm, 0), f'hm_{s}': a_vec(hm, 0), f'hdn_{s}': a_vec(hd, 1), f'ic_{s}': a_vec([ic], 0), f'm0_{s}': a_vec([m0], 0), f'h1_{s}': a_vec([h1], 0)}
                    for k, a in A_.items(): sdv = np.sqrt(max(a @ Vc @ a, 0)); lo[k], hi[k] = qm[k] - 1.96 * sdv, qm[k] + 1.96 * sdv
                    vmm = a_vec(mm, 0) @ cov['A'] @ a_vec(mm, 0); vc = a_vec([c26], 0) @ Vc @ a_vec([c26], 0)
                    if s == 'A': a = a_vec(mm, 0) - a_vec([c26], 0); sdv = np.sqrt(max(a @ Vc @ a, 0))
                    else: sdv = np.sqrt(max(vmm + vc, 0))                    # 予測 3（マウス）の B: ミトは A の当てはめ、C26 は B の当てはめ
                    lo[f'p3m_{s}'], hi[f'p3m_{s}'] = qm[f'p3m_{s}'] - 1.96 * sdv, qm[f'p3m_{s}'] + 1.96 * sdv
                q0_keep = dict(q0); q0.update({k: qm[k] for k in ('hmdrop_A', 'hmdrop_B')}); record(name, lo, hi); q0.update(q0_keep)
                for k in ('mm_A', 'hm_A'): out[f'{name}_ratio_{k}'] = float(qm[k] / qt[k])
            tm[name] = time.time() - t0
    for k, v in tm.items(): out[f'sec_{k}'] = v
    return out

def run_condition(args):
    cfg, ci, cond, seed = args; t = time.time(); acc = []
    with np.errstate(all='ignore'):
        for rs in seed.spawn(cfg['reps']):
            r = one_rep(np.random.default_rng(rs), cfg, cond)
            if r is not None: acc.append(r)
    keys = sorted(set().union(*[a.keys() for a in acc])) if acc else []
    m = {k: float(np.nanmean([a.get(k, np.nan) for a in acc])) for k in keys}
    row = dict(cond=ci, **{k: ('-'.join(map(str, v)) if isinstance(v, list) else v) for k, v in cond.items()}, reps=cfg['reps'], reps_ok=len(acc), **m)
    return row, time.time() - t

def main():
    import multiprocessing as mp
    cfg = yaml.safe_load(open(sys.argv[1])); outp = sys.argv[2]; workers = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    conds = S.conditions(cfg); seeds = np.random.SeedSequence(cfg['seed']).spawn(len(conds)); t0 = time.time()
    jobs = [(cfg, ci, c, s) for ci, (c, s) in enumerate(zip(conds, seeds))]; res = []
    def save():
        rows = [r for r, _ in res]; keys = list(rows[0]) + sorted(set().union(*[r.keys() for r in rows]) - set(rows[0]))
        with open(outp + '.tsv', 'w') as fh:
            fh.write('\t'.join(keys) + '\n')
            for r in rows: fh.write('\t'.join((f'{r[k]:.4f}' if isinstance(r.get(k), float) else str(r.get(k, 'nan'))) for k in keys) + '\n')
    if workers > 1:
        with mp.get_context('spawn').Pool(workers) as pool_:
            for i, r in enumerate(pool_.imap_unordered(run_condition, jobs, chunksize=1)):
                res.append(r); save(); print(f'{i + 1}/{len(jobs)} conditions, {time.time() - t0:.0f} s', flush=True)
    else:
        for j in jobs: res.append(run_condition(j)); save()
    json.dump(dict(n_conditions=len(conds), reps=cfg['reps'], workers=workers, wall_sec=time.time() - t0, cpu_sec_per_rep=float(np.mean([t for _, t in res])) / cfg['reps']), open(outp + '.timing.json', 'w'), indent=1)

if __name__ == '__main__': main()
