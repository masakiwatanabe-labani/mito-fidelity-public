#!/usr/bin/env python3
"""POST HOC item 1 (prereg/POSTHOC_PLAN.md, tag posthoc-plan-v1): re-run of three simulations with replicate-level output.

The simulation code (sim/loo_sim.py, sim/one_sim.py) is imported unchanged. Configuration files, seeds
(SeedSequence([seed, cond]) -> 300 replicates) and one_rep are those of the original runs. The only addition is output:
for each replicate, point estimate, true value, limits of the adopted (combined) interval and the fraction of failed resamples
of hm_A (three patient cohorts combined), hm_no18715_A (without GSE18715) and ic_A (mitochondrial myopathy vs dystrophy).
Check: the replicate rows go through the original aggregate(); every column of the existing TSV must agree to 4 decimals
(except `sec`, the mean run time of a replicate).

Usage: OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 env/venv/bin/python analysis/posthoc/01_rerun_sim.py <v10|v7|one> <workers>
Output: analysis/posthoc/01_replicates_<sim>.tsv.gz, 01_reproduction_<sim>.tsv, a line in RUNLOG.tsv
"""
import os, sys, time, csv, gzip, json
import numpy as np, yaml
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'sim'))
OUT = os.path.join(ROOT, 'analysis', 'posthoc')
SIMS = {'v10': ('loo', 'sim/config_loo_v10.yaml', 'sim/results/loo_v10.tsv'),
        'v7': ('loo', 'sim/config_loo_final_v7.yaml', 'sim/results/loo_final_v7.tsv'),
        'one': ('one', 'sim/config_one_v9.yaml', 'sim/results/one_v9.tsv')}
NAMES = ('hm_A', 'hm_no18715_A', 'ic_A')


def conditions(kind, cfg):
    if kind == 'loo':
        import loo_sim
        return loo_sim.conditions(cfg)
    fp = cfg['conditions'] if os.path.isabs(cfg['conditions']) else os.path.join(ROOT, cfg['conditions'])   # as in one_sim.main
    conds = [{k: (int(v) if k == 'cond' else v if k == 'platform' else float(v)) for k, v in row.items()} for row in csv.DictReader(open(fp), delimiter='\t')]
    return conds[:cfg['max_conditions']] if cfg.get('max_conditions') else conds


def run_condition(args):
    """Same loop as run_condition of the original modules; additionally returns the replicate-level values."""
    kind, cfg, cond = args
    import loo_sim, one_sim
    mod = loo_sim if kind == 'loo' else one_sim
    ss = np.random.SeedSequence([cfg['seed'], cond['cond']]); rows = []; reps = []
    for r, child in enumerate(ss.spawn(cfg['reps'])):
        try:
            o = mod.one_rep(np.random.default_rng(child), cfg, cond)
        except Exception as e:
            sys.stderr.write(f"cond {cond['cond']}: {type(e).__name__}: {e}\n"); continue
        rows.append(o)
        for nm in NAMES:
            est, tr = o[nm + '_est'], o[nm + '_truth']
            if kind == 'loo':   # combined interval, exactly as in loo_sim.aggregate
                blo, bhi, alo, ahi = o[nm + '_boot_lo'], o[nm + '_boot_hi'], o[nm + '_an_lo'], o[nm + '_an_hi']
                with np.errstate(invalid='ignore'):
                    lo = est - np.sqrt((est - blo) ** 2 + (est - alo) ** 2); hi = est + np.sqrt((bhi - est) ** 2 + (ahi - est) ** 2)
                lo = -np.inf if np.isnan(lo) else lo; hi = np.inf if np.isnan(hi) else hi; fail = o[nm + '_boot_fail']
            else:               # one_sim stores the combined interval
                lo, hi, fail = o[nm + '_lo'], o[nm + '_hi'], o[nm + '_fail']
            reps.append((cond['cond'], r, nm, est, tr, lo, hi, fail))
    return mod.aggregate(rows, cond), reps


def main():
    sim = sys.argv[1]; workers = int(sys.argv[2]); kind, cfgp, old = SIMS[sim]; os.chdir(ROOT)
    cfg = yaml.safe_load(open(cfgp)); conds = conditions(kind, cfg); t0 = time.time()
    import multiprocessing as mp
    aggs = {}; fh = gzip.open(f'{OUT}/01_replicates_{sim}.tsv.gz', 'wt'); fh.write('cond\trep\tquantity\test\ttruth\tlower\tupper\tboot_fail\n')
    with mp.get_context('spawn').Pool(workers) as pool:
        for i, (agg, reps) in enumerate(pool.imap_unordered(run_condition, [(kind, cfg, c) for c in conds])):
            aggs[int(agg['cond'])] = agg
            for x in reps: fh.write('\t'.join([str(x[0]), str(x[1]), x[2]] + [repr(float(v)) for v in x[3:]]) + '\n')
            if (i + 1) % 10 == 0 or i + 1 == len(conds): print(f'{sim}: {i + 1}/{len(conds)} conditions, {time.time() - t0:.0f} s', flush=True)
    fh.close(); wall = time.time() - t0
    # ---- reproduction of the existing summary (formatted as the original writer did: floats with 4 decimals)
    oldrows = {int(r['cond']): r for r in csv.DictReader(open(old), delimiter='\t')}; bad = []; ncmp = 0
    for c, o in oldrows.items():
        new = {k: (f'{v:.4f}' if isinstance(v, float) else str(v)) for k, v in aggs[c].items()}
        for k, v in o.items():
            if k in ('sec', 'sec_bayes'): continue
            ncmp += 1
            if new.get(k) != v:
                try: same = abs(float(new.get(k, 'nan')) - float(v)) < 5e-5 or (np.isnan(float(new.get(k, 'nan'))) and np.isnan(float(v)))
                except ValueError: same = False
                if not same: bad.append((c, k, v, new.get(k)))
    with open(f'{OUT}/01_reproduction_{sim}.tsv', 'w') as f:
        f.write('cond\tcolumn\texisting\tre-run\n'); [f.write('\t'.join(map(str, b)) + '\n') for b in bad]
    line = dict(item='1', run=f'rerun_{sim}', config=cfgp, seed=cfg['seed'], reps=cfg['reps'], n_boot=cfg['n_boot'], conditions=len(conds), workers=workers, wall_sec=round(wall), cells_compared=ncmp, cells_different=len(bad), date=time.strftime('%Y-%m-%d %H:%M'))
    new = not os.path.exists(f'{OUT}/RUNLOG.tsv')
    with open(f'{OUT}/RUNLOG.tsv', 'a') as f:
        if new: f.write('item\trun\tdetails\n')
        f.write(f"1\trerun_{sim}\t{json.dumps(line, ensure_ascii=False)}\n")
    print(f'{sim}: compared {ncmp} cells of {len(oldrows)} conditions, different: {len(bad)}; wall {wall:.0f} s', flush=True)
    if bad: print('REPRODUCTION FAILED', bad[:10]); sys.exit(1)


if __name__ == '__main__': main()
