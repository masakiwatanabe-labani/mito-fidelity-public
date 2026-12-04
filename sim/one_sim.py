#!/usr/bin/env python3
"""1 成分の設計（指示書 第 9 版）のシミュレーション。共通成分 c だけを推定し、対象データの効果を ĉ だけに回帰する。

生成:  ミトのグループ k のデータセットの効果 = comp × ( a_k·c + b_mito·n + u_k + v ) ＋ 測定誤差     （n: 傷害一般の応答。c と相関 ρ）
        対象データの効果 = comp × ( a·c + b·n + 固有の変動 ) ＋ 測定誤差                               （c 以外の変動を必ず持つ）
推定:  ĉ = グループの効果の平均（ā·c + b_mito·n を推定する）。誤差分散 vc は、各グループを平均に合わせた残差から（2 成分のときと同じ）。
        係数 π = Σw·ĉ·y ÷ (Σw·ĉ² − Σw·vc)。区間は、再標本化の区間と解析的な区間（サンドイッチ）を幅の 2 乗和で合わせる。
        予測 5 は、組み直した mdx の効果（1 データ、8 対 7）そのものを成分とし、誤差分散はその効果の分散。
真値:  対象データの真の効果（固有の変動を含む）を、推定に使ったグループの真の信号（ā·c + b_mito·n）の平均に回帰した値（被覆率はこれに対して数える）。
世界:  A = 共通成分がある／ B = 共通成分はないが、傷害一般の応答 n は全グループが持つ／ B0 = どちらもない（固有の変化だけ）
筋書き: A = c を持つ（n も持つ）／ A0 = c は持たず n だけ持つ（「c と相関する別の成分」による偽陽性を見る）／ Z = c も n も持たない
使い方: OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 env/venv/bin/python sim/one_sim.py <config.yaml> <out_base> <workers>"""
import os, sys, time, json, csv
import numpy as np, yaml
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate_v2 as S
from loo_sim import DS, mean_var
import loo_sim
F = np.float32

def coef1(b, v, ch, vc):
    """1 成分の係数（B）と、0 列目の解析的な SE。"""
    w = (1 / v)[:, None]; a11 = (w * ch * ch).sum(0); m11 = a11 - (w * vc).sum(0); m11 = np.where(m11 <= 1e-9 * a11, np.nan, m11); pc = (w * ch * b).sum(0) / m11
    r = b[:, 0] - pc[0] * ch[:, 0]; p = w[:, 0] * (ch[:, 0] * r + vc[:, 0] * pc[0]); return pc, float(np.sqrt((p * p).sum()) / m11[0]) if np.isfinite(m11[0]) else np.nan

def generate(rng, cfg, cond):
    G, B = cfg['n_genes'], cfg['n_boot']; NZ = cfg['noise']; comp_arr = cfg['array_compression']; L = cond['effect']; sp = cfg['sparsity']
    rho, lat, aSD, uSD, vmult, plat, pih, cons = (cond[k] for k in ('rho', 'latent', 'a_sd', 'specific', 'var_mult', 'platform', 'pi_h', 'conserved')); bm, bh, dn, bex, amyo = (cond[k] for k in ('b_mito', 'b_human', 'delta_n', 'b_ex', 'a_myotube'))
    sdof = lambda key: np.sqrt(vmult) * np.exp(rng.normal(NZ[key]['meanlog'], NZ[key]['sdlog'], G)); c, n = S.loadings(rng, G, rho, sp, L)
    spec = lambda sd=1.0: (rng.standard_normal(G) * (rng.random(G) < sp) * L * sd); comp = lambda p: comp_arr if (p == 'array' and plat == 'ledger') else 1.0
    nk = lambda d, species='mouse': d['noise'] if plat == 'ledger' else ('mouse_rnaseq' if species == 'mouse' else 'human_rnaseq'); groups = []
    for g in cfg['mito_groups']:
        a = float(np.clip(1 + aSD * rng.standard_normal(), 0.1, None)); u = spec(uSD); uB = spec(np.sqrt(uSD ** 2 + 1)); dss = []
        for d in g['datasets']:
            x = DS(rng, d['name'], d['n_case'], d['n_ctrl'], sdof(nk(d)), lat, B, d['platform']); k = comp(d['platform']); v = spec(uSD / 2)
            x.sig = {'A': k * (a * c + bm * n), 'B': k * (bm * n), 'B0': 0 * c}; x.effect = {'A': x.sig['A'] + k * (u + v), 'B': x.sig['B'] + k * (uB + v), 'B0': k * (uB + v)}; dss.append(x)
        groups.append(dict(name=g['name'], ds=dss))
    keep = rng.random(G) < cons; ch_, nh_ = c * keep, n * keep; T = {}
    def target(key, d, scen, species='human', arms=1):
        n1 = d['arms'] * d['n_per_arm'] if arms > 1 else d.get('n_case', d.get('n_mito')); x = DS(rng, d['name'], n1, d.get('n_ctrl', d.get('n_dys')), sdof(nk(d, species)), lat, B, d.get('platform', 'array'), species, arms=arms)
        k = comp(d.get('platform', 'array')); cc, nn = (ch_, nh_) if species == 'human' else (c, n); m = spec(uSD) if arms == 1 else spec(uSD) + sum(spec(uSD / 2) for _ in range(arms)) / arms
        if key == 'ic': m = spec(uSD) - spec(uSD)
        x.eff = {s: k * (a * cc + b_ * nn + m) for s, (a, b_) in scen.items()}; T.setdefault(key, []).append(x)
    V = cfg['targets']
    for d in V['human_mito']: target('hm', d, {'A': (pih, bh), 'A0': (0.0, bh), 'Z': (0.0, 0.0)})
    target('ic', V['human_internal'], {'A': (pih, dn), 'A0': (0.0, dn), 'Z': (0.0, 0.0)})          # ミト − ジストロフィー。n の係数の差が delta_n
    for d in V['human_dystrophy']: target('hd', d, {'A': (0.0, cfg['truth']['pi_n']), 'A0': (0.0, 0.0)})
    target('myo', V['myotube'], {'A': (amyo, 0.0), 'A0': (0.0, 0.0), 'N': (0.0, 0.5)}, 'mouse', arms=V['myotube']['arms'])
    target('ex', V['exercise'], dict({'A': (0.0, 0.0), 'N': (0.0, bex)}, **{f'E{int(round(a * 10))}': (a, 0.0) for a in cfg.get('exercise_alt', [])}), 'mouse')
    d = V['mdx']; mdx = DS(rng, d['name'], d['n_case'], d['n_ctrl'], sdof(nk(d)), lat, B, d['platform']); mdx.sig = n + spec(uSD); mdx.effect = {'A': mdx.sig}
    return dict(groups=groups, T=T, mdx=mdx, hn=nh_)

def one_rep(rng, cfg, cond):
    loo_sim.VC_MODE = 'scaled'; R = generate(rng, cfg, cond); groups, T = R['groups'], R['T']; K = len(groups); out = {}; t0 = time.time()
    def put(name, pcs, ses, truth):
        arr = sum(pcs) / len(pcs); se = np.sqrt(sum(s * s for s in ses)) / len(ses); pt = arr[0]; bs = arr[1:]; ok = np.isfinite(bs)
        lo = np.percentile(np.where(ok, bs, -np.inf), 2.5, method='lower'); hi = np.percentile(np.where(ok, bs, np.inf), 97.5, method='higher')
        if not np.isfinite(pt): lo, hi = -np.inf, np.inf
        with np.errstate(invalid='ignore'): cl = pt - np.sqrt((pt - lo) ** 2 + (1.96 * se) ** 2); cu = pt + np.sqrt((hi - pt) ** 2 + (1.96 * se) ** 2)
        out[name + '_est'] = float(pt); out[name + '_truth'] = float(truth); out[name + '_lo'] = float(cl) if np.isfinite(cl) else -np.inf; out[name + '_hi'] = float(cu) if np.isfinite(cu) else np.inf; out[name + '_fail'] = float(1 - ok.mean())
    tr = lambda eff, sig: float((sig * eff).sum() / (sig * sig).sum()) if (sig * sig).sum() > 0 else 0.0
    gb = lambda g, w: sum(x.b(w) for x in g['ds']) / len(g['ds']); gs = lambda g, w: sum(x.sig[w] for x in g['ds']) / len(g['ds'])
    for w in ('A', 'B', 'B0'):
        GB = [gb(g, w) for g in groups]; GS = [gs(g, w) for g in groups]
        for k, g in enumerate(groups):
            ch, vc = mean_var([GB[j] for j in range(K) if j != k]); cs = sum(GS[j] for j in range(K) if j != k) / (K - 1); r = [coef1(x.b(w), x.v, ch, vc) for x in g['ds']]
            put(f'loo{k}_{w}', [a for a, _ in r], [s for _, s in r], np.mean([tr(x.effect[w], cs) for x in g['ds']]))
        if w == 'A': chA, vcA = mean_var(GB); csA = sum(GS) / K; out['rel_c'] = float(1 - vcA[:, 0].mean() / (chA[:, 0] ** 2).mean()); out['corr_c_truth'] = float(np.corrcoef(chA[:, 0], csA)[0, 1])
    def tgt(name, xs, s):
        r = []
        for x in xs: x.effect = {s: x.eff[s]}; r.append(coef1(x.b(s), x.v, chA, vcA))
        put(name, [a for a, _ in r], [q for _, q in r], np.mean([tr(x.eff[s], csA) for x in xs]))
    for s in ('A', 'A0', 'Z'): tgt(f'hm_{s}', T['hm'], s); tgt(f'ic_{s}', T['ic'], s)
    for s in ('A', 'A0'): tgt(f'hm_no18715_{s}', T['hm'][:2], s)
    for s in ('A', 'A0', 'N'): tgt(f'myo_{s}', T['myo'], s)
    for s in T['ex'][0].eff: tgt(f'ex_{s}', T['ex'], s)
    # 予測 5: mdx の効果を成分に
    m = R['mdx']; mb = m.b('A').astype(np.float64); mv = np.repeat(m.v[:, None].astype(np.float64), mb.shape[1], 1)
    for s in ('A', 'A0'):
        r = []
        for x in T['hd']: x.effect = {s: x.eff[s]}; r.append(coef1(x.b(s), x.v, mb, mv))
        put(f'dmd_{s}', [a for a, _ in r], [q for _, q in r], np.mean([tr(x.eff[s], m.sig) for x in T['hd']]))
    out['sec'] = time.time() - t0; return out

def aggregate(rows, cond):
    r = dict(cond); r['reps_ok'] = len(rows); A = lambda k: np.array([x.get(k, np.nan) for x in rows], float); J = {}
    for nm in sorted({k[:-4] for k in rows[0] if k.endswith('_est')}):
        est, tr, lo, hi = A(nm + '_est'), A(nm + '_truth'), A(nm + '_lo'), A(nm + '_hi'); J[nm] = (lo, hi)
        r[nm + '_cover'] = float(((lo <= tr) & (tr <= hi)).mean()); r[nm + '_pos'] = float((lo > 0).mean()); r[nm + '_neg'] = float((hi < 0).mean()); r[nm + '_lt03'] = float((hi < 0.3).mean()); r[nm + '_inf'] = float((~np.isfinite(hi - lo)).mean())
        r[nm + '_width'] = float(np.median(hi - lo)); r[nm + '_truth'] = float(np.nanmean(tr)); r[nm + '_est_median'] = float(np.nanmedian(est)); r[nm + '_fail'] = float(np.nanmean(A(nm + '_fail')))
        if nm.startswith('ex_'): ge = tr >= 0.3; r[nm + '_lt03_truth_ge03'] = float((hi < 0.3)[ge].mean()) if ge.any() else float('nan'); r[nm + '_truth_ge03_frac'] = float(ge.mean())
    for w in ('A', 'B', 'B0'):
        npos = sum((J[f'loo{k}_{w}'][0] > 0).astype(int) for k in range(4)); r[f'p1_{w}_rule3'] = float((npos >= 3).mean()); r[f'p1_{w}_npos_mean'] = float(npos.mean())
    for s in ('A', 'A0'): r[f'p2_{s}_pos_and_sign'] = float(((J[f'hm_{s}'][0] > 0) & (A(f'hm_no18715_{s}_est') > 0)).mean())
    for k in ('rel_c', 'corr_c_truth', 'sec'): r[k] = float(np.nanmean(A(k)))
    return r

def run_condition(args):
    cfg, cond = args; ss = np.random.SeedSequence([cfg['seed'], cond['cond']]); rows = []
    for child in ss.spawn(cfg['reps']):
        try: rows.append(one_rep(np.random.default_rng(child), cfg, cond))
        except Exception as e: sys.stderr.write(f"cond {cond['cond']}: {type(e).__name__}: {e}\n")
    return aggregate(rows, cond)

def main():
    cfg = yaml.safe_load(open(sys.argv[1])); base = sys.argv[2]; workers = int(sys.argv[3]); t0 = time.time()
    conds = [{k: (int(v) if k == 'cond' else v if k == 'platform' else float(v)) for k, v in row.items()} for row in csv.DictReader(open(cfg['conditions']), delimiter='\t')]
    if cfg.get('max_conditions'): conds = conds[:cfg['max_conditions']]
    done = set()
    if os.path.exists(base + '.tsv'): done = {int(r['cond']) for r in csv.DictReader(open(base + '.tsv'), delimiter='\t')}
    todo = [c for c in conds if c['cond'] not in done]; print(len(conds), 'conditions,', len(todo), 'to run', flush=True); import multiprocessing as mp; wr = None
    with mp.get_context('spawn').Pool(workers) as pool:
        for i, r in enumerate(pool.imap_unordered(run_condition, [(cfg, c) for c in todo])):
            if wr is None:
                new = not os.path.exists(base + '.tsv'); fh = open(base + '.tsv', 'a', newline=''); cols = list(r) if new else list(csv.DictReader(open(base + '.tsv'), delimiter='\t').fieldnames); wr = csv.DictWriter(fh, cols, delimiter='\t', extrasaction='ignore')
                if new: wr.writeheader()
            wr.writerow({k: (f'{v:.4f}' if isinstance(v, float) else v) for k, v in r.items()}); fh.flush(); print(f'{i + 1}/{len(todo)} conditions, {time.time() - t0:.0f} s', flush=True)
    json.dump(dict(n_conditions=len(conds), reps=cfg['reps'], workers=workers, wall_sec=time.time() - t0), open(base + '.timing.json', 'w'))
if __name__ == '__main__': main()
