#!/usr/bin/env python3
"""2 成分（DELE1 依存成分 d、非特異的傷害成分 n）の生成・推定・射影のシミュレーション（最小実装）。
設計は sim/DESIGN.md。推定は速い近似（遺伝子ごとの最小二乗と重みつき射影）で、階層ベイズではない。
使い方: env/venv/bin/python sim/simulate.py sim/config_small.yaml sim/results/small"""
import sys, time, itertools, json
import numpy as np, yaml

def loadings(rng, G, rho, sparsity, sd):
    """2 成分の負荷量。0 でない遺伝子の集合と大きさの両方に相関 rho を入れる。"""
    z = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], size=G)
    u = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], size=G)
    thr = np.quantile(np.abs(u), 1 - sparsity, axis=0)
    mask = np.abs(u) >= thr
    L = z * mask * sd
    return L[:, 0], L[:, 1]

def gene_sd(rng, G, p):
    return np.exp(rng.normal(p['meanlog'], p['sdlog'], size=G))

def two_group(rng, eff, sd, n1, n0):
    """疾患対対照の差と標準誤差（遺伝子ごと、等分散）。"""
    y1 = eff[:, None] + sd[:, None] * rng.standard_normal((len(eff), n1))
    y0 = sd[:, None] * rng.standard_normal((len(eff), n0))
    b = y1.mean(1) - y0.mean(1)
    s2 = (((y1 - y1.mean(1, keepdims=True)) ** 2).sum(1) + ((y0 - y0.mean(1, keepdims=True)) ** 2).sum(1)) / (n1 + n0 - 2)
    return b, np.sqrt(s2 * (1 / n1 + 1 / n0))

def fit_2x2(rng, alpha, gamma, sd, cells, sexeff):
    """2×2（＋性別）を遺伝子ごとに最小二乗で当て、交互作用 γ の推定値と SE を返す。"""
    C = np.repeat([0, 0, 1, 1], cells); D = np.repeat([0, 1, 0, 1], cells)
    S = np.concatenate([np.arange(c) % 2 for c in cells])           # 各セルで雌雄をほぼ半々
    X = np.column_stack([np.ones(len(C)), C, D, C * D, S]).astype(float)
    mu = np.outer(alpha, C) + np.outer(gamma, C * D) + np.outer(sexeff, S)
    Y = mu + sd[:, None] * rng.standard_normal(mu.shape)
    XtXi = np.linalg.inv(X.T @ X); B = Y @ X @ XtXi
    res = Y - B @ X.T; s2 = (res ** 2).sum(1) / (X.shape[0] - X.shape[1])
    return B[:, 3], np.sqrt(s2 * XtXi[3, 3])

def wls(b, s, X):
    w = 1 / s ** 2; A = (X * w[:, None]).T @ X
    return np.linalg.solve(A, (X * w[:, None]).T @ b)

def project(rng, b, s, dh, nh, bins, n_perm, n_boot):
    """b を (dh, nh) に射影。係数、遺伝子ブートストラップの区間、並べ替えの p 値（上側）。"""
    X = np.column_stack([dh, nh]); joint = wls(b, s, X); single = wls(b, s, dh[:, None])[0]
    G = len(b); boot = np.empty((n_boot, 2))
    for i in range(n_boot):
        ix = rng.integers(0, G, G); boot[i] = wls(b[ix], s[ix], X[ix])
    null = np.empty(n_perm); order = np.arange(G)
    for i in range(n_perm):
        perm = order.copy()
        for k in bins: perm[k] = rng.permutation(k)
        null[i] = wls(b, s, np.column_stack([dh[perm], nh]))[0]
    return dict(pi_d=joint[0], pi_n=joint[1], pi_d_single=single, lo=np.quantile(boot[:, 0], 0.025), hi=np.quantile(boot[:, 0], 0.975),
                p_perm=(1 + (null >= joint[0]).sum()) / (1 + n_perm), boot=boot[:, 0])

def one_rep(rng, cfg, rho, effect, cells, val, contam):
    G = cfg['n_genes']; d, n = loadings(rng, G, rho, cfg['sparsity'], effect)
    mexpr = rng.normal(5, 2, G); order = np.argsort(mexpr); bins = np.array_split(order, cfg['n_expr_bins'])
    sexeff = np.where(rng.random(G) < 0.05, rng.normal(0, cfg['sex_effect_sd'], G), 0.0)
    sd_m = gene_sd(rng, G, cfg['noise']['mouse_rnaseq'])
    # 推定用: 2×2。G58R の効果 = DELE1 依存分 d + 非特異的な分 + モデル固有の分。交互作用 γ = -d
    spec = lambda: rng.normal(0, 1, G) * (rng.random(G) < cfg['sparsity']) * effect
    alpha = cfg['truth']['pi_n'] * n + contam * spec()
    gh, gse = fit_2x2(rng, alpha + d, -d, sd_m, cells, sexeff); dh = -gh
    # 推定用: 非ミト障害 2 件の平均を n の推定値にする（DESIGN.md の案 b）
    bs = []
    for inj in cfg['estimation']['injuries']:
        eff = inj['strength'] * n + cfg['estimation']['injury_specific_sd'] * spec()
        bs.append(two_group(rng, eff, sd_m, inj['n_case'], inj['n_ctrl'])[0])
    nh = np.mean(bs, axis=0)
    # 検証用: 種間で保存される遺伝子だけ負荷量が残る
    keep = rng.random(G) < val['conserved']; dv, nv = d * keep, n * keep
    sd_v = gene_sd(rng, G, cfg['noise'][val['platform']]); comp = cfg['array_compression'] if 'array' in val['platform'] else 1.0
    out = {}
    for label, pid in (('mito', cfg['truth']['pi_d_mito']), ('nonmito_specific', 0.0), ('nonmito_shared', cfg['truth']['pi_d_mito'])):
        true_b = comp * (pid * dv + cfg['truth']['pi_n'] * nv + contam * spec())
        b, s = two_group(rng, true_b, sd_v, val['n_case'], val['n_ctrl'])
        r = project(rng, b, s, dh, nh, bins, cfg['n_perm'], cfg['n_boot'])
        r['truth'] = wls(true_b, np.ones(G), np.column_stack([d, n]))[0]    # 真の成分への真の射影係数
        out[label] = r
    res = dict(cor_d=np.corrcoef(dh, d)[0, 1], cor_n=np.corrcoef(nh, n)[0, 1], cor_dn_hat=np.corrcoef(dh, nh)[0, 1])
    for k, r in out.items():
        res.update({f'{k}_pi_d': r['pi_d'], f'{k}_pi_d_single': r['pi_d_single'], f'{k}_truth': r['truth'],
                    f'{k}_cover': float(r['lo'] <= r['truth'] <= r['hi']), f'{k}_sig_perm': float(r['p_perm'] < 0.05)})
    for k in ('nonmito_specific', 'nonmito_shared'):                        # 特異性の差（ブートストラップの差の区間）
        diff = out['mito']['boot'] - out[k]['boot']
        res[f'delta_vs_{k}'] = out['mito']['pi_d'] - out[k]['pi_d']; res[f'delta_sig_vs_{k}'] = float(np.quantile(diff, 0.025) > 0)
    return res

def run_condition(args):
    cfg, ci, (rho, effect, cells, val, contam), seed = args
    t = time.time(); acc = []
    with np.errstate(all='ignore'):      # macOS の Accelerate で matmul が偽の警告を出すため（値は有限であることを下で確認）
        for rs in seed.spawn(cfg['reps']): acc.append(one_rep(np.random.default_rng(rs), cfg, rho, effect, cells, val, contam))
    m = {k: float(np.mean([a[k] for a in acc])) for k in acc[0]}
    assert all(np.isfinite(v) for v in m.values()), (ci, m)
    return dict(cond=ci, rho=rho, effect=effect, twobytwo='-'.join(map(str, cells)), validation=val['name'], contamination=contam, reps=cfg['reps'], **m), time.time() - t

def main():
    import multiprocessing as mp
    cfg = yaml.safe_load(open(sys.argv[1])); outp = sys.argv[2]; workers = int(sys.argv[3]) if len(sys.argv) > 3 else 1; g = cfg['grid']
    conds = list(itertools.product(g['rho'], g['effect'], g['twobytwo'], g['validation'], g['contamination']))
    seeds = np.random.SeedSequence(cfg['seed']).spawn(len(conds)); t0 = time.time()   # 条件ごとに独立な乱数列。並列数に結果は依存しない
    jobs = [(cfg, ci, c, s) for ci, (c, s) in enumerate(zip(conds, seeds))]
    if workers > 1:
        with mp.get_context('spawn').Pool(workers) as pool: res = pool.map(run_condition, jobs, chunksize=1)
    else: res = [run_condition(j) for j in jobs]
    rows = [r for r, _ in res]; timing = [t for _, t in res]; keys = list(rows[0])
    with open(outp + '.tsv', 'w') as fh:
        fh.write('\t'.join(keys) + '\n')
        for r in rows: fh.write('\t'.join(f'{r[k]:.4f}' if isinstance(r[k], float) else str(r[k]) for k in keys) + '\n')
    json.dump(dict(n_conditions=len(conds), reps=cfg['reps'], n_genes=cfg['n_genes'], workers=workers, wall_sec=time.time() - t0, cpu_sec_per_condition=float(np.mean(timing)), cpu_sec_per_rep=float(np.mean(timing)) / cfg['reps']), open(outp + '.timing.json', 'w'), indent=1)
    print(open(outp + '.timing.json').read())

if __name__ == '__main__': main()
