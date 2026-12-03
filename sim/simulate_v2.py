#!/usr/bin/env python3
"""2 成分（DELE1 依存成分 d、非特異的傷害成分 n）のシミュレーション 第 2 版。設計は sim/DESIGN.md。

第 1 版からの変更:
- 残差 SD の分布を sim/noise_estimated.yaml（実データの対照群から推定）に差し替え
- サンプル間で共有される潜在因子（遺伝子間の相関のもと）を入れられる
- 推定法を 3 つ: single（d̂ だけへの射影）、joint（d̂ と n̂ への同時回帰、素朴）、eiv（成分の推定誤差を引いた同時回帰）
- 複数データの統合推定（逆分散の固定効果 FE と、データセット間の t）
- 予測 1・2・3・5 の検出力と偽陽性率

使い方: OMP_NUM_THREADS=1 env/venv/bin/python sim/simulate_v2.py sim/config_main.yaml sim/results_v1/main 14
"""
import sys, time, itertools, json
import numpy as np, yaml
from scipy import stats

# ---------------------------------------------------------------- 生成
def loadings(rng, G, rho, sparsity, sd):
    z = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], size=G)
    u = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], size=G)
    mask = np.abs(u) >= np.quantile(np.abs(u), 1 - sparsity, axis=0)
    L = z * mask * sd
    return L[:, 0], L[:, 1]

def noise(rng, sd, N, f, K=3):
    """遺伝子 × サンプルの残差。割合 f の分散を K 個の潜在因子（サンプル間で共有）に回す。"""
    E = rng.standard_normal((len(sd), N), dtype=np.float32)
    if f > 0:
        E = np.sqrt(1 - f) * E + np.sqrt(f / K) * (rng.standard_normal((len(sd), K), dtype=np.float32) @ rng.standard_normal((K, N), dtype=np.float32))
    return sd[:, None].astype(np.float32) * E

def diff_stats(Y, g1, g0, d0=4.0):
    """2 群の差と（中央値へ寄せた）標準誤差。Y: 残差＋効果、g1/g0: 列の添字。"""
    y1, y0 = Y[:, g1], Y[:, g0]; n1, n0 = len(g1), len(g0); df = n1 + n0 - 2
    s2 = (y1.var(1, ddof=1) * (n1 - 1) + y0.var(1, ddof=1) * (n0 - 1)) / df
    s2 = (d0 * np.median(s2) + df * s2) / (d0 + df)
    return (y1.mean(1) - y0.mean(1)).astype(np.float64), np.sqrt(s2 * (1 / n1 + 1 / n0)).astype(np.float64)

def fit_2x2(rng, alpha, gamma, sd, cells, sexeff, f):
    C = np.repeat([0, 0, 1, 1], cells); D = np.repeat([0, 1, 0, 1], cells)
    S = np.concatenate([np.arange(c) % 2 for c in cells])
    X = np.column_stack([np.ones(len(C)), C, D, C * D, S]).astype(float)
    Y = np.outer(alpha, C) + np.outer(gamma, C * D) + np.outer(sexeff, S) + noise(rng, sd, len(C), f)
    XtXi = np.linalg.inv(X.T @ X); B = Y @ X @ XtXi; res = Y - B @ X.T; df = X.shape[0] - X.shape[1]
    s2 = (res ** 2).sum(1) / df; s2 = (4 * np.median(s2) + df * s2) / (4 + df)
    return B[:, 3], np.sqrt(s2 * XtXi[3, 3])

# ---------------------------------------------------------------- 推定
def project(b, s, dh, nh, vd, vn, vx=None):
    """b を成分に射影。戻り値: {single, joint, eiv} それぞれ (pi_d, se_d, pi_n, se_n)。SE は遺伝子を単位にしたロバスト分散。"""
    w = 1 / s ** 2; X = np.column_stack([dh, nh]); Xw = X * w[:, None]; A = Xw.T @ X; c = Xw.T @ b
    out = {}
    a11 = (w * dh * dh).sum(); p = (w * dh * b).sum() / a11; r = b - p * dh
    out['single'] = (p, np.sqrt((w ** 2 * r ** 2 * dh ** 2).sum()) / a11, np.nan, np.nan)
    for name, M in (('joint', A), ('eiv', A - np.diag([(w * vd).sum(), (w * vn).sum()]))):
        if np.linalg.det(M) <= 1e-12 * A[0, 0] * A[1, 1] or M[0, 0] <= 0 or M[1, 1] <= 0:     # 誤差の補正で行列が壊れた（成分の信号が誤差に埋もれた）
            out[name] = (np.nan, np.nan, np.nan, np.nan); continue
        Mi = np.linalg.inv(M); beta = Mi @ c; r = b - X @ beta
        meat = (Xw * (r ** 2)[:, None]).T @ Xw; V = Mi @ meat @ Mi
        out[name] = (beta[0], np.sqrt(V[0, 0]), beta[1], np.sqrt(V[1, 1]))
    if vx is not None:
        # eiv2: n̂ の誤差に「傷害モデルごとの固有部分」（2 つのモデルの差から推定した vx）も入れ、スコアに補正項を入れたロバスト分散を使う
        vn2 = vn + vx; M = A - np.diag([(w * vd).sum(), (w * vn2).sum()])
        if np.linalg.det(M) <= 1e-12 * A[0, 0] * A[1, 1] or M[0, 0] <= 0 or M[1, 1] <= 0: out['eiv2'] = (np.nan,) * 4
        else:
            Mi = np.linalg.inv(M); beta = Mi @ c; r = b - X @ beta
            psi = Xw * r[:, None] + np.column_stack([w * vd * beta[0], w * vn2 * beta[1]])
            V = Mi @ (psi.T @ psi) @ Mi; out['eiv2'] = (beta[0], np.sqrt(V[0, 0]), beta[1], np.sqrt(V[1, 1]))
    return out

def pool(est, se):
    """統合推定。FE: 逆分散の固定効果。T: データセットを単位にした平均と t 区間（遺伝子単位の SE を使わない）。"""
    est, se = np.asarray(est, float), np.asarray(se, float); ok = np.isfinite(est) & np.isfinite(se) & (se > 0); k = int(ok.sum())
    if k < 2: return dict(fe=np.nan, fe_lo=np.nan, fe_hi=np.nan, t=np.nan, t_lo=np.nan, t_hi=np.nan)
    e, s = est[ok], se[ok]; w = 1 / s ** 2; fe = (w * e).sum() / w.sum(); fse = np.sqrt(1 / w.sum())
    m = e.mean(); tse = e.std(ddof=1) / np.sqrt(k); tq = stats.t.ppf(0.975, k - 1)
    return dict(fe=fe, fe_lo=fe - 1.96 * fse, fe_hi=fe + 1.96 * fse, t=m, t_lo=m - tq * tse, t_hi=m + tq * tse)

# ---------------------------------------------------------------- 1 反復
def one_rep(rng, cfg, cond):
    rho, effect, cells, pid, contam, conserved, lat = (cond[k] for k in ('rho', 'effect', 'twobytwo', 'pi_d', 'contamination', 'conserved', 'latent'))
    G = cfg['n_genes']; NZ = cfg['noise']; pin = cfg['truth']['pi_n']; comp_arr = cfg['array_compression']
    sdof = lambda key: np.exp(rng.normal(NZ[key]['meanlog'], NZ[key]['sdlog'], G))
    d, n = loadings(rng, G, rho, cfg['sparsity'], effect)
    spec = lambda: rng.standard_normal(G) * (rng.random(G) < cfg['sparsity']) * effect
    sexeff = np.where(rng.random(G) < 0.05, rng.normal(0, cfg['sex_effect_sd'], G), 0.0)
    # ---- 推定用
    alpha = pin * n + contam * spec()
    gh, gse = fit_2x2(rng, alpha + d, -d, sdof('mouse_2x2'), cells, sexeff, lat); dh, vd = -gh, gse ** 2
    bs, vs = [], []
    for inj in cfg['estimation']['injuries']:
        N1, N0 = inj['n_case'], inj['n_ctrl']; eff = inj['strength'] * n + cfg['estimation']['injury_specific_sd'] * spec()
        Y = noise(rng, sdof(inj['noise']), N1 + N0, lat); Y[:, :N1] += eff[:, None].astype(np.float32)
        b, s = diff_stats(Y, np.arange(N1), np.arange(N1, N1 + N0)); bs.append(b); vs.append(s ** 2)
    nh = np.mean(bs, 0); vn = np.sum(vs, 0) / len(bs) ** 2
    vx = ((bs[0] - bs[1]) ** 2 - vs[0] - vs[1]) / 4 if cfg.get('eiv2') and len(bs) == 2 else None   # 固有部分の分散（遺伝子ごとの不偏な推定。負も可）
    res = dict(cor_d=np.corrcoef(dh, d)[0, 1], cor_n=np.corrcoef(nh, n)[0, 1], rel_d=1 - vd.mean() / dh.var(), rel_n=1 - vn.mean() / nh.var())
    keepH = rng.random(G) < conserved                                   # ヒトで保存される遺伝子
    EST = ('single', 'joint', 'eiv') + (('eiv2',) if vx is not None else ())
    def dataset(spec_ds, scen):
        """spec_ds: 検証用データの定義。scen: {名前: (pi_d, pi_n)}。同じ残差で複数の真値を作る。"""
        N1, N0 = spec_ds['n_case'], spec_ds['n_ctrl']; human = spec_ds['species'] == 'human'
        comp = comp_arr if spec_ds['platform'] == 'array' else 1.0
        dv, nv = (d * keepH, n * keepH) if human else (d, n); m = contam * spec()
        E = noise(rng, sdof(spec_ds['noise']), N1 + N0, lat); g1, g0 = np.arange(N1), np.arange(N1, N1 + N0); out = {}
        for name, (pd_, pn_) in scen.items():
            tb = comp * (pd_ * dv + pn_ * nv + m); Y = E.copy(); Y[:, :N1] += tb[:, None].astype(np.float32)
            b, s = diff_stats(Y, g1, g0); pr = project(b, s, dh, nh, vd, vn, vx)
            Xt = np.column_stack([d, n]); tr = np.linalg.lstsq(Xt, tb, rcond=None)[0]
            out[name] = dict(pr=pr, truth_d=tr[0], truth_n=tr[1])
        return out
    V = cfg['validation']
    # ---- マウス・ミト（予測 1）と C26（予測 3 マウス）
    mm = [dataset(s, {'alt': (pid, pin), 'null': (0.0, pin)}) for s in V['mouse_mito']]
    c26 = dataset(V['mouse_non_primary'], {'specific': (0.0, pin), 'shared': (pid, pin)})
    # ---- ヒト・ミト（予測 2）
    hm = [dataset(s, {'alt': (pid, pin), 'null': (0.0, pin)}) for s in V['human_mito']]
    # ---- ヒトの筋ジストロフィー（予測 5）: 非特異的傷害成分
    hd = [dataset(s, {'alt': (0.0, pin), 'null': (0.0, 0.0)}) for s in V['human_dystrophy']]
    for e in EST:
        # 個別データの偏りと被覆（代表: マウス RNA-seq の 1 件目、ヒト RNA-seq）
        for tag, ds in (('m0', mm[0]), ('h_rnaseq', hm[V['human_ref_index']])):
            p, se = ds['alt']['pr'][e][0], ds['alt']['pr'][e][1]; t = ds['alt']['truth_d']
            res[f'{e}_{tag}_ratio'] = p / t; res[f'{e}_{tag}_cover'] = float(abs(p - t) <= 1.96 * se) if np.isfinite(p) else np.nan
            res[f'{e}_{tag}_fail'] = float(not np.isfinite(p))
        # 予測 1: マウス・ミトの統合で正、95% 区間が 0 をまたがない
        for scen in ('alt', 'null'):
            pl = pool([x[scen]['pr'][e][0] for x in mm], [x[scen]['pr'][e][1] for x in mm]); tr = np.mean([x[scen]['truth_d'] for x in mm])
            for k in ('fe', 't'):
                res[f'{e}_P1_{k}_{scen}_sig'] = float(pl[f'{k}_lo'] > 0)
                if scen == 'alt': res[f'{e}_P1_{k}_ratio'] = pl[k] / tr; res[f'{e}_P1_{k}_cover'] = float(pl[f'{k}_lo'] <= tr <= pl[f'{k}_hi'])
        # 予測 2: ヒト・ミトの統合で正、GSE18715 を除いても正（符号だけの版と、区間が 0 をまたがない版）
        for scen in ('alt', 'null'):
            est = [x[scen]['pr'][e][0] for x in hm]; se = [x[scen]['pr'][e][1] for x in hm]; drop = V['human_drop_index']
            pl = pool(est, se); pl2 = pool([v for i, v in enumerate(est) if i != drop], [v for i, v in enumerate(se) if i != drop])
            res[f'{e}_P2_sign_{scen}'] = float(pl['t'] > 0 and pl2['t'] > 0)
            res[f'{e}_P2_fe_ci_{scen}'] = float(pl['fe_lo'] > 0 and pl2['fe'] > 0); res[f'{e}_P2_t_ci_{scen}'] = float(pl['t_lo'] > 0 and pl2['t'] > 0)
            if scen == 'alt':
                tr = np.mean([x[scen]['truth_d'] for x in hm]); res[f'{e}_P2_fe_ratio'] = pl['fe'] / tr; res[f'{e}_P2_fe_cover'] = float(pl['fe_lo'] <= tr <= pl['fe_hi'])
        # 予測 3（マウス）: ミトの統合 − C26 > 0
        pl = pool([x['alt']['pr'][e][0] for x in mm], [x['alt']['pr'][e][1] for x in mm]); fse = (pl['fe_hi'] - pl['fe_lo']) / 3.92
        for scen in ('specific', 'shared'):
            p, se = c26[scen]['pr'][e][0], c26[scen]['pr'][e][1]
            res[f'{e}_P3m_{scen}_sig'] = float((pl['fe'] - p) - 1.96 * np.sqrt(fse ** 2 + se ** 2) > 0) if np.isfinite(p + pl['fe']) else 0.0
        # 予測 5: ヒトのジストロフィーの統合で非特異的傷害成分が正
        if e != 'single':
            for scen in ('alt', 'null'):
                pl = pool([x[scen]['pr'][e][2] for x in hd], [x[scen]['pr'][e][3] for x in hd])
                for k in ('fe', 't'): res[f'{e}_P5_{k}_{scen}_sig'] = float(pl[f'{k}_lo'] > 0)
    # ---- 予測 3（ヒト）: GSE43698 の内部対比（ミト 対 ジストロフィー、同じアレイ・同じ対照）。直接の群間差を射影する
    ic = V['human_internal']; N1, N0 = ic['n_mito'], ic['n_dys']; dv, nv = d * keepH, n * keepH; m1, m0 = contam * spec(), contam * spec()
    E = noise(rng, sdof(ic['noise']), N1 + N0, lat); g1, g0 = np.arange(N1), np.arange(N1, N1 + N0)
    for scen, pd_dys in (('specific', 0.0), ('shared', pid)):
        Y = E.copy(); Y[:, :N1] += (comp_arr * (pid * dv + pin * nv + m1))[:, None].astype(np.float32); Y[:, N1:] += (comp_arr * (pd_dys * dv + pin * nv + m0))[:, None].astype(np.float32)
        b, s = diff_stats(Y, g1, g0); pr = project(b, s, dh, nh, vd, vn, vx)
        for e in EST: res[f'{e}_P3h_{scen}_sig'] = float(pr[e][0] - 1.96 * pr[e][1] > 0) if np.isfinite(pr[e][0]) else 0.0
        # サンプルのラベルの並べ替え（joint の係数）。遺伝子間の相関に頑健な帰無
        obs = pr['joint'][0]; cnt = 1; w = 1 / s ** 2; X = np.column_stack([dh, nh]); Ai = np.linalg.inv((X * w[:, None]).T @ X); H = (Ai @ (X * w[:, None]).T)[0]
        idx = np.arange(N1 + N0)
        for _ in range(cfg['n_label_perm']):
            pm = rng.permutation(idx); bp = Y[:, pm[:N1]].mean(1) - Y[:, pm[N1:]].mean(1); cnt += (H @ bp) >= obs
        res[f'joint_P3h_{scen}_perm_sig'] = float(cnt / (cfg['n_label_perm'] + 1) < 0.05)
    return res

# ---------------------------------------------------------------- 実行
def conditions(cfg):
    out = []
    for block in cfg['grid']['blocks']:
        keys = list(block)
        for combo in itertools.product(*[block[k] for k in keys]): out.append(dict(zip(keys, combo)))
    return out

def run_condition(args):
    cfg, ci, cond, seed = args; t = time.time(); acc = []
    with np.errstate(all='ignore'):
        for rs in seed.spawn(cfg['reps']): acc.append(one_rep(np.random.default_rng(rs), cfg, cond))
    m = {k: float(np.nanmean([a[k] for a in acc])) if np.isfinite([a[k] for a in acc]).any() else float('nan') for k in acc[0]}
    row = dict(cond=ci, **{k: ('-'.join(map(str, v)) if isinstance(v, list) else v) for k, v in cond.items()}, reps=cfg['reps'], **m)
    return row, time.time() - t

def main():
    import multiprocessing as mp
    cfg = yaml.safe_load(open(sys.argv[1])); outp = sys.argv[2]; workers = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    cfg['noise'] = {k: v for k, v in cfg['noise'].items()}
    conds = conditions(cfg); seeds = np.random.SeedSequence(cfg['seed']).spawn(len(conds)); t0 = time.time()
    jobs = [(cfg, ci, c, s) for ci, (c, s) in enumerate(zip(conds, seeds))]
    if workers > 1:
        with mp.get_context('spawn').Pool(workers) as pool_:
            res = []
            for i, r in enumerate(pool_.imap(run_condition, jobs, chunksize=1)):
                res.append(r)
                if (i + 1) % 25 == 0: print(f'{i + 1}/{len(jobs)} conditions, {time.time() - t0:.0f} s', flush=True)
    else: res = [run_condition(j) for j in jobs]
    rows = [r for r, _ in res]; timing = [t for _, t in res]; keys = list(rows[0])
    with open(outp + '.tsv', 'w') as fh:
        fh.write('\t'.join(keys) + '\n')
        for r in rows: fh.write('\t'.join(f'{r[k]:.4f}' if isinstance(r[k], float) else str(r[k]) for k in keys) + '\n')
    json.dump(dict(n_conditions=len(conds), reps=cfg['reps'], n_genes=cfg['n_genes'], workers=workers, wall_sec=time.time() - t0, cpu_sec_per_condition=float(np.mean(timing)), cpu_sec_per_rep=float(np.mean(timing)) / cfg['reps']), open(outp + '.timing.json', 'w'), indent=1)
    print(open(outp + '.timing.json').read())

if __name__ == '__main__': main()
