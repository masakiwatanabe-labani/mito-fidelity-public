#!/usr/bin/env python3
"""新設計の階層ベイズ（データ間の層つき）。loo_sim.py から呼ばれる。指示書 第 6 版「同じ 40 条件で 1 回だけ試す」用で、調整はしていない。

モデル（要約統計量が入力。遺伝子 g、行 r = 推定用のミトのグループ・非ミトのモデル・対象データ）:
  y_rg ~ Normal( λ_r1·c_g + λ_r2·n_g ,  s_rg² + φ_r² )
  (c_g, n_g) ~ 2 変量正規（SD σ_c、σ_n、相関 ρ）          … 負荷量。解析的に積分する
  ミトのグループ k:  λ = (1 + δ_k, b_k)、Σ δ_k = 0、δ_k ~ Normal(0, ω)   … データ間の層（a のばらつき）
                     φ = σ_u（グループ固有の変動。グループで共通の大きさ）       … データ間の層（モデル固有の変動）
  非ミトのモデル j:  λ = (0, 1)、φ = σ_m
  対象データ t:      λ = (a_t, b_t)、φ = τ_t
事後分布は最頻値とヘッセ行列によるラプラス近似。区間は a_t ± 1.96 SD。統合は対象データの a_t の平均（同じ当てはめの中の共分散を使う）。
1 つ抜きは、抜いたグループのデータセットを対象データとして当てはめ直す。グループ間の統合は独立とみなして分散を足す。
"""
import os
os.environ.setdefault('JAX_ENABLE_X64', '1')
import numpy as np, jax, jax.numpy as jnp
from scipy.optimize import minimize
jax.config.update('jax_enable_x64', True)
_F = {}

def _build(K, J, T):
    def unpack(th):
        i = 0; d = th[i:i + K - 1]; i += K - 1; delta = jnp.concatenate([d, -jnp.sum(d, keepdims=True)]); b = th[i:i + K]; i += K; at = th[i:i + T]; i += T; bt = th[i:i + T]; i += T
        lsu, lsm = th[i], th[i + 1]; i += 2; ltau = th[i:i + T]; i += T; lsc, lsn, zr, lom = th[i], th[i + 1], th[i + 2], th[i + 3]
        return delta, b, at, bt, lsu, lsm, ltau, lsc, lsn, zr, lom
    def nll(th, Y, S2):
        delta, b, at, bt, lsu, lsm, ltau, lsc, lsn, zr, lom = unpack(th)
        l1 = jnp.concatenate([1 + delta, jnp.zeros(J), at]); l2 = jnp.concatenate([b, jnp.ones(J), bt])
        phi2 = jnp.concatenate([jnp.full(K, jnp.exp(2 * lsu)), jnp.full(J, jnp.exp(2 * lsm)), jnp.exp(2 * ltau)])
        Dinv = 1 / (S2 + phi2[None, :]); sc, sn, rho = jnp.exp(lsc), jnp.exp(lsn), jnp.tanh(zr); detS = sc ** 2 * sn ** 2 * (1 - rho ** 2)
        p11, p22, p12 = sn ** 2 / detS, sc ** 2 / detS, -rho * sc * sn / detS
        q11 = p11 + Dinv @ (l1 * l1); q22 = p22 + Dinv @ (l2 * l2); q12 = p12 + Dinv @ (l1 * l2); dq = q11 * q22 - q12 ** 2
        v1 = (Dinv * Y) @ l1; v2 = (Dinv * Y) @ l2
        quad = jnp.sum(Dinv * Y * Y, 1) - (q22 * v1 * v1 - 2 * q12 * v1 * v2 + q11 * v2 * v2) / dq
        logdet = -jnp.sum(jnp.log(Dinv), 1) + jnp.log(dq) + jnp.log(detS)
        om = jnp.exp(lom)
        prior = jnp.sum(delta ** 2) / (2 * om ** 2) + K * lom + om ** 2 / (2 * 0.25) + jnp.sum((b - 0.5) ** 2) / 2 + jnp.sum(at ** 2 + bt ** 2) / 200 \
            + ((lsu - jnp.log(0.3)) ** 2 + (lsm - jnp.log(0.3)) ** 2 + jnp.sum((ltau - jnp.log(0.3)) ** 2) + (lsc - jnp.log(0.3)) ** 2 + (lsn - jnp.log(0.3)) ** 2) / 8 + zr ** 2 / 8
        return 0.5 * jnp.sum(logdet + quad) + prior
    return jax.jit(jax.value_and_grad(nll)), jax.jit(jax.hessian(nll))

def fit(mito, nonp, targets):
    """mito, nonp, targets: [(effect G, var G), ...]。戻り値: 対象データの a の平均、その SD、収束したか。"""
    K, J, T = len(mito), len(nonp), len(targets)
    if (K, J, T) not in _F: _F[(K, J, T)] = _build(K, J, T)
    vg, hess = _F[(K, J, T)]; rows = mito + nonp + targets; Y = jnp.asarray(np.column_stack([r[0] for r in rows]), jnp.float64); S2 = jnp.asarray(np.column_stack([r[1] for r in rows]), jnp.float64)
    th0 = np.concatenate([np.zeros(K - 1), np.full(K, 0.5), np.full(T, 0.3), np.full(T, 0.3), np.log([0.2, 0.2]), np.full(T, np.log(0.2)), np.log([0.3, 0.3]), [0.0], [np.log(0.3)]])
    f = lambda th: tuple(np.asarray(x, np.float64) for x in vg(jnp.asarray(th), Y, S2))
    try:
        res = minimize(lambda th: f(th), th0, jac=True, method='L-BFGS-B', options=dict(maxiter=500))
        H = np.asarray(hess(jnp.asarray(res.x), Y, S2)); cov = np.linalg.inv(H); i0 = 2 * K - 1; sub = cov[i0:i0 + T, i0:i0 + T]
        m = float(res.x[i0:i0 + T].mean()); var = float(sub.sum() / T ** 2)
        if not np.isfinite(var) or var <= 0 or np.any(np.linalg.eigvalsh(H) <= 0): return m, np.nan, False
        return m, np.sqrt(var), True
    except Exception:
        return np.nan, np.nan, False

def run(R, cfg):
    import loo_sim as LS
    groups, nonp, T = R['groups'], R['nonp'], R['T']; K = len(groups); out = {}
    gstat = lambda g, w: (sum(x.b(w)[:, 0] for x in g['ds']) / len(g['ds']), sum(x.v for x in g['ds']) / len(g['ds']) ** 2)
    gsig = lambda g, w: sum(x.sig[w] for x in g['ds']) / len(g['ds'])
    def put(name, m, sd, tr):
        out[f'bayes_{name}_cover'] = float(m - 1.96 * sd <= tr <= m + 1.96 * sd) if np.isfinite(sd) else np.nan; out[f'bayes_{name}_pos'] = float(m - 1.96 * sd > 0) if np.isfinite(sd) else 0.0   # 当てはめが失敗したら「正とは言えない」
        out[f'bayes_{name}_est'] = m; out[f'bayes_{name}_truth'] = tr; out[f'bayes_{name}_width'] = 3.92 * sd; out[f'bayes_{name}_fail'] = float(not np.isfinite(sd))
    for w in ('A', 'B'):
        N = [(x.b(w)[:, 0], x.v) for x in nonp]; nsig = sum(x.sig[w] for x in nonp) / len(nonp); ms, vs, trs = [], [], []
        for k, g in enumerate(groups):
            tr_groups = [groups[j] for j in range(K) if j != k]; cs = sum(gsig(h, w) for h in tr_groups) / (K - 1)
            # 抜いたグループは、データセットの平均を 1 つの対象データとして当てる（同じグループのデータセットは固有の変動を共有するので、別々の行にすると共通成分に数えられてしまう）
            m, sd, ok = fit([gstat(h, w) for h in tr_groups], N, [gstat(g, w)])
            ms.append(m); vs.append(sd ** 2); trs.append(LS.truth(sum(x.effect[w] for x in g['ds']) / len(g['ds']), cs, nsig)[0] if w == 'A' else 0.0)
        put(f'loo_m_{w}', float(np.mean(ms)), float(np.sqrt(np.sum(vs)) / K), float(np.mean(trs)))
    M = [gstat(g, 'A') for g in groups]; N = [(x.b('A')[:, 0], x.v) for x in nonp]; csig = sum(gsig(g, 'A') for g in groups) / K; nsig = sum(x.sig['A'] for x in nonp) / len(nonp)
    for key in ('hm', 'ic'):
        for s in ('A', 'A0'):
            m, sd, ok = fit(M, N, [(x.b(s)[:, 0], x.v) for x in T[key]]); put(f'{key}_{s}', m, sd, float(np.mean([LS.truth(x.effect[s], csig, nsig)[0] for x in T[key]])))
    return out
