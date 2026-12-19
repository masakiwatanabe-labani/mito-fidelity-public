#!/usr/bin/env python3
"""POST HOC item 11 (prereg/POSTHOC_PLAN.md, version 1.3): simulation of a target that carries only the injury component.

Configuration sim/config_loo_v10.yaml (40 conditions, 300 replicates, n_boot 100, seed of the configuration, seed of a
replicate SeedSequence([seed, cond])). sim/loo_sim.py is imported unchanged for everything except three functions that are
copied here: mean_var (verbatim; it reads the module-level VC_MODE that one_rep sets), generate and one_rep. The only
changes, marked "ADDED (item 11)", are scenarios of the human mitochondrial target (`hm`) and the summary of them:
  Z0..Z4: (coefficient of the common component, coefficient of the injury component) = (0, b), b = -0.5, 0, 0.5, 1.0, 1.5
  P0..P4: (pi_h, b) with the same b.   Z2 is the existing scenario A0 and P2 the existing scenario A (b_mito = 0.5).
The added scenarios draw no random number, so the existing quantities are unchanged and the five b are paired within a
replicate. The difference from sim/loo_sim.py is written to 11_diff_from_loo_sim.txt.

Usage: OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 env/venv/bin/python analysis/posthoc/11_injury_only_target.py time
       (20 replicates of the first condition; prints the time only, no result)
       OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 env/venv/bin/python analysis/posthoc/11_injury_only_target.py run <workers>
Output: 11_replicates.tsv.gz, 11_reproduction.tsv, 11_injury_only_target.tsv, 11_diff_from_loo_sim.txt, a line in RUNLOG.tsv.
The reading rule is fixed in the plan (11-5)."""
import os, sys, time, csv, gzip, json, inspect, difflib
import numpy as np, yaml
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'sim'))
import loo_sim as LS
from loo_sim import S, F, WORLDS, DS, coef, truth          # unchanged code of the simulation
OUT = os.path.join(ROOT, 'analysis', 'posthoc'); CFG = 'sim/config_loo_v10.yaml'; OLD = 'sim/results/loo_v10.tsv'
B_TARGET = (-0.5, 0.0, 0.5, 1.0, 1.5)                         # ADDED (item 11)
NEW_SCEN = [f'{p}{i}' for p in 'ZP' for i in range(len(B_TARGET))]   # ADDED (item 11)

# ====================================================================== copies from sim/loo_sim.py (see 11_diff_from_loo_sim.txt)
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
    for d in V['human_mito']: target('hm', d, dict({'A': (pih, bm), 'A0': (0.0, bm)}, **{f'Z{i}': (0.0, b) for i, b in enumerate(B_TARGET)}, **{f'P{i}': (pih, b) for i, b in enumerate(B_TARGET)}))   # ADDED (item 11): scenarios of the target only; no random number is drawn for them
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
    for s in NEW_SCEN:   # ADDED (item 11): summaries of the added scenarios (coefficient of the common component, and of the injury component 'hmn')
        tags = [t for t in est if t[:3] == ('A', 'hm', s)]; summarize(f'hm_{s}', *pooled(tags)); summarize(f'hm_no18715_{s}', *pooled(tags[:2]))
        summarize(f'hmn_{s}', *pooled(tags, 'pn')); summarize(f'hmn_no18715_{s}', *pooled(tags[:2], 'pn'))
    for a in cfg.get('exercise_alt', []): s = f'E{int(round(a * 10))}'; summarize(f'ex_{s}', *pooled([t for t in est if t[:3] == ('A', 'ex', s)]))
    out['sec'] = time.time() - t0
    if cfg.get('bayes'):
        import loo_bayes; t1 = time.time(); out.update(loo_bayes.run(R, cfg)); out['sec_bayes'] = time.time() - t1
    return out

# ====================================================================== end of the copies


def write_diff():
    out = []
    for name in ('mean_var', 'generate', 'one_rep'):
        a = inspect.getsource(getattr(LS, name)).split('\n'); b = inspect.getsource(globals()[name]).split('\n')
        d = list(difflib.unified_diff(a, b, f'sim/loo_sim.py:{name}', f'analysis/posthoc/11_injury_only_target.py:{name}', lineterm='', n=0))
        out += [f'### {name}: ' + ('identical' if not d else f'{sum(l.startswith("+") and not l.startswith("+++") for l in d)} lines added or changed, {sum(l.startswith("-") and not l.startswith("---") for l in d)} lines removed or changed')] + d + ['']
    open(f'{OUT}/11_diff_from_loo_sim.txt', 'w').write('Difference between the three functions copied into analysis/posthoc/11_injury_only_target.py and their originals in sim/loo_sim.py\n(unified diff without context; every other function is imported from sim/loo_sim.py unchanged).\n\n' + '\n'.join(out))


def comb(o, nm):   # combined interval, exactly as in loo_sim.aggregate
    est = o[nm + '_est']; blo, bhi, alo, ahi = o[nm + '_boot_lo'], o[nm + '_boot_hi'], o[nm + '_an_lo'], o[nm + '_an_hi']
    with np.errstate(invalid='ignore'):
        lo = est - np.sqrt((est - blo) ** 2 + (est - alo) ** 2); hi = est + np.sqrt((bhi - est) ** 2 + (ahi - est) ** 2)
    return (-np.inf if np.isnan(lo) else lo), (np.inf if np.isnan(hi) else hi)


def run_condition(args):
    """Same loop as loo_sim.run_condition (same seeds); additionally returns the replicate-level values of the added scenarios."""
    cfg, cond, nrep = args; ss = np.random.SeedSequence([cfg['seed'], cond['cond']]); rows = []; reps = []
    for r, child in enumerate(ss.spawn(cfg['reps'])[:nrep]):
        try: o = one_rep(np.random.default_rng(child), cfg, cond)
        except Exception as e: sys.stderr.write(f"cond {cond['cond']}: {type(e).__name__}: {e}\n"); continue
        rows.append(o)
        same = all(o[f'{q}_Z2_est'] == o[f'{q}_A0_est'] and o[f'{q}_P2_est'] == o[f'{q}_A_est'] for q in ('hm', 'hm_no18715'))   # b = 0.5 is the existing scenario
        for s in NEW_SCEN:
            for q in ('hm', 'hm_no18715'):
                nm = f'{q}_{s}'; lo, hi = comb(o, nm); nn = nm.replace('hm_', 'hmn_', 1)
                reps.append((cond['cond'], r, s[0], B_TARGET[int(s[1])], q, o[nm + '_est'], o[nm + '_truth'], lo, hi, o[nm + '_boot_fail'], o[nn + '_est'], o[nn + '_truth'], int(same)))
    return LS.aggregate(rows, cond), reps


def summarize_runs(R, conds):
    import pandas as pd
    rows = []; SETS = {'Z': 'true coefficient of the common component 0', 'P': 'true coefficient of the common component pi_h'}
    QL = {'hm': 'three cohorts combined', 'hm_no18715': 'without GSE18715'}
    def stats(d):
        e = d.est - d.truth
        return dict(n_replicates=len(d), mean_est=d.est.mean(), mean_truth=d.truth.mean(), mean_est_minus_truth=e.mean(), median_est_minus_truth=e.median(), frac_upper_lt_0=(d.upper < 0).mean(), frac_lower_gt_0=(d.lower > 0).mean(),
                    frac_excluding_0=((d.upper < 0) | (d.lower > 0)).mean(), frac_upper_lt_03=(d.upper < 0.3).mean(), mean_boot_fail=d.boot_fail.mean(), mean_est_injury=d.pn_est.mean(), mean_truth_injury=d.pn_truth.mean(), p025_est=d.est.quantile(0.025), p975_est=d.est.quantile(0.975))
    def slope(b, m): return float(np.polyfit(np.asarray(b, float), np.asarray(m, float), 1)[0])
    for (st, q), D in R.groupby(['set', 'quantity'], sort=False):
        base = dict(set=st, set_label=SETS[st], quantity=q, quantity_label=QL[q])
        for b, d in D.groupby('b'):
            rows.append(dict(base, level='pooled over 40 conditions', cond='', b=b, **stats(d)))
            cc = d.groupby('cond').apply(lambda x: np.corrcoef(x.est, x.pn_est)[0, 1])
            rows[-1].update(corr_est_common_injury_median=cc.median(), corr_est_common_injury_min=cc.min(), corr_est_common_injury_max=cc.max())
            for c, x in d.groupby('cond'): rows.append(dict(base, level='condition', cond=c, b=b, **stats(x), corr_est_common_injury=cc[c]))
        mp = D.groupby('b').est.mean(); mc = D.groupby(['cond', 'b']).est.mean().unstack('b'); sc = mc.apply(lambda r: slope(mc.columns, r.values), axis=1)
        rows.append(dict(base, level='slope of the mean estimate on b, pooled', cond='', slope=slope(mp.index, mp.values), slope_min_over_conditions=sc.min(), slope_max_over_conditions=sc.max(), cond_of_min=int(sc.idxmin()), cond_of_max=int(sc.idxmax())))
        for c, v in sc.items(): rows.append(dict(base, level='slope of the mean estimate on b, condition', cond=c, slope=v))
    T = pd.DataFrame(rows)
    z = T[(T.set == 'Z') & (T.quantity == 'hm')]; sl = float(z[z.level == 'slope of the mean estimate on b, pooled'].slope.iloc[0]); fx = z[z.level == 'pooled over 40 conditions'].set_index('b').frac_excluding_0
    reading = 'also within the generative model, the estimate is pulled by the coefficient of the injury component' if (abs(sl) > 0.10 or (fx > 0.10).any()) else 'within the generative model, no shift'
    T['reading'] = ''; T.loc[(T.set == 'Z') & (T.quantity == 'hm') & (T.level == 'slope of the mean estimate on b, pooled'), 'reading'] = reading
    first = ['set', 'set_label', 'quantity', 'quantity_label', 'level', 'cond', 'b']; T = T[first + [c for c in T.columns if c not in first]]
    T.to_csv(f'{OUT}/11_injury_only_target.tsv', sep='\t', index=False, float_format='%.4f')
    return T, reading, sl, {float(k): round(float(v), 4) for k, v in fx.items()}


def main():
    mode = sys.argv[1]; os.chdir(ROOT); cfg = yaml.safe_load(open(CFG)); conds = LS.conditions(cfg)
    if mode == 'time':     # estimate of the run time from 20 replicates of the first condition; no result is printed or kept
        t0 = time.time(); run_condition((cfg, conds[0], 20)); dt = time.time() - t0
        print(f'20 replicates: {dt:.0f} s; {len(conds)} conditions x {cfg["reps"]} replicates on one worker: {dt / 20 * len(conds) * cfg["reps"] / 3600:.1f} h'); return
    workers = int(sys.argv[2]); write_diff(); t0 = time.time(); started = time.strftime('%Y-%m-%d %H:%M:%S %Z')
    import multiprocessing as mp, pandas as pd
    aggs = {}; fh = gzip.open(f'{OUT}/11_replicates.tsv.gz', 'wt'); fh.write('cond\trep\tset\tb\tquantity\test\ttruth\tlower\tupper\tboot_fail\tpn_est\tpn_truth\tb05_identical_to_existing\n')
    with mp.get_context('spawn').Pool(workers) as pool:
        for i, (agg, reps) in enumerate(pool.imap_unordered(run_condition, [(cfg, c, cfg['reps']) for c in conds])):
            aggs[int(agg['cond'])] = agg
            for x in reps: fh.write('\t'.join([str(x[0]), str(x[1]), x[2], repr(float(x[3])), x[4]] + [repr(float(v)) for v in x[5:12]] + [str(x[12])]) + '\n')
            if (i + 1) % 10 == 0 or i + 1 == len(conds): print(f'{i + 1}/{len(conds)} conditions, {time.time() - t0:.0f} s', flush=True)
    fh.close(); wall = time.time() - t0
    # ---- reproduction of the existing summary first (formatted as the original writer did: floats with 4 decimals; all columns except the run time)
    oldrows = {int(r['cond']): r for r in csv.DictReader(open(OLD), delimiter='\t')}; bad = []; ncmp = 0
    for c, o in oldrows.items():
        new = {k: (f'{v:.4f}' if isinstance(v, float) else str(v)) for k, v in aggs[c].items()}
        for k, v in o.items():
            if k in ('sec', 'sec_bayes'): continue
            ncmp += 1
            if new.get(k) != v:
                try: same = abs(float(new.get(k, 'nan')) - float(v)) < 5e-5 or (np.isnan(float(new.get(k, 'nan'))) and np.isnan(float(v)))
                except ValueError: same = False
                if not same: bad.append((c, k, v, new.get(k)))
    with open(f'{OUT}/11_reproduction.tsv', 'w') as f:
        f.write('cond\tcolumn\texisting\tre-run\n'); [f.write('\t'.join(map(str, b)) + '\n') for b in bad]
    print(f'reproduction: compared {ncmp} cells of {len(oldrows)} conditions, different: {len(bad)}; wall {wall:.0f} s', flush=True)
    log = dict(config=CFG, seed=cfg['seed'], reps=cfg['reps'], n_boot=cfg['n_boot'], conditions=len(conds), workers=workers, started=started, wall_sec=round(wall), cells_compared=ncmp, cells_different=len(bad), b_target=list(B_TARGET))
    def runlog(**kw):
        with open(f'{OUT}/RUNLOG.tsv', 'a') as f: f.write(f"11\tinjury_only_target\t{json.dumps(dict(log, **kw, date=time.strftime('%Y-%m-%d %H:%M')), ensure_ascii=False)}\n")
    if bad or len(aggs) != len(conds) or len(oldrows) != len(conds): runlog(stopped='existing summary not reproduced'); print('STOP: REPRODUCTION FAILED', bad[:10]); sys.exit(1)
    R = pd.read_csv(f'{OUT}/11_replicates.tsv.gz', sep='\t'); nexp = len(conds) * cfg['reps'] * len(NEW_SCEN) * 2
    notfin = float(1 - np.isfinite(R.est).mean()) if len(R) else 1.0; missing = 1 - len(R) / nexp
    if max(notfin, missing) > 0.05: runlog(stopped='more than 5% of replicates not computable', frac_not_finite=notfin, frac_missing=missing); print('STOP: not computable', notfin, missing); sys.exit(1)
    T, reading, sl, fx = summarize_runs(R[np.isfinite(R.est)], conds)
    runlog(replicate_rows=len(R), frac_est_not_finite=notfin, frac_rows_missing=missing, b05_identical_to_existing_scenarios=bool(R.b05_identical_to_existing.all()), slope_pooled_true0_three_cohorts=round(sl, 4), frac_interval_excluding_0_by_b=fx, reading=reading)
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
    print(T[T.level.isin(['pooled over 40 conditions', 'slope of the mean estimate on b, pooled'])].drop(columns=['set_label', 'quantity_label', 'cond']).to_string(index=False)); print('reading:', reading)


if __name__ == '__main__': main()
