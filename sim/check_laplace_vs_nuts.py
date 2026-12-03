#!/usr/bin/env python3
"""階層モデル（正規の事前分布）のラプラス近似を、同じ事後分布の NUTS と比べる。3 条件 × 1 データ。
使い方: env/venv/bin/python sim/check_laplace_vs_nuts.py > sim/results/laplace_vs_nuts.txt"""
import os, sys, time
os.environ['JAX_ENABLE_X64'] = '1'
import numpy as np, yaml
sys.path.insert(0, 'sim'); import interval_methods as IM
import jax, jax.numpy as jnp, numpyro
from numpyro.infer import MCMC, NUTS
cfg = yaml.safe_load(open('sim/config_intervals.yaml')); F = IM.F
print('cond\tquantity\tlaplace_mean\tlaplace_sd\tnuts_mean\tnuts_sd\tsd_ratio(laplace/nuts)\tnuts_min_ess\tsec_nuts')
for ci, cond in enumerate([dict(rho=0.5, pi_d=0.2, effect=1.0, twobytwo=[6, 6, 6, 6], latent=0.0, contamination=1.0, conserved=0.8), dict(rho=0.5, pi_d=0.2, effect=0.5, twobytwo=[4, 4, 4, 4], latent=0.0, contamination=1.0, conserved=0.8), dict(rho=0.9, pi_d=0.2, effect=0.5, twobytwo=[4, 4, 4, 4], latent=0.2, contamination=1.0, conserved=0.8)]):
    rng = np.random.default_rng(1000 + ci); R = IM.generate(rng, cfg, cond); R['_Y22sq'] = R['Y22'] ** 2
    for i in R['inj']: i['_sq'] = i['Y'] ** 2
    e0 = IM.est_stats(R, IM.counts(rng, R['cellid'], 0), [IM.counts(rng, i['grp'], 0) for i in R['inj']])
    T = [t for t in R['T'] if t['kind'] == 'two']; U = len(T); bs, vs = [], []
    for t in T:
        t['_sq'] = t['E'] ** 2; b, v = IM.two_stats(t['E'], t['_sq'], t['grp'], np.ones((len(t['grp']), 1), F)); bs.append(b[:, 0] + t['eff']['A']); vs.append(v[:, 0])
    y = np.column_stack([e0['dh'][:, 0], e0['m'][0][:, 0], e0['m'][1][:, 0]] + bs).astype(float); Db = np.column_stack([e0['vd'][:, 0], e0['v'][0][:, 0], e0['v'][1][:, 0]] + vs).astype(float)
    Rm = np.eye(U); tau_index = np.arange(U); pi0 = np.array([IM.coef((b[:, None]).astype(F), v[:, None].astype(F), e0)[:2] for b, v in zip(bs, vs)])[:, :, 0]
    sd0 = np.sqrt(np.maximum([e0['dh'].var() - e0['vd'].mean(), e0['nh'].var() - e0['vn2'].mean()], 1e-4))
    post, cov = IM.bayes_fit('normal', y, Db, Rm, tau_index, pi0, sd0); Bm = IM._BAYES[('normal', y.shape, Rm.shape)]
    nlp = Bm['vg']; yj, Dj = jnp.asarray(y), jnp.asarray(Db); size = Bm['size']
    def model():
        th = numpyro.sample('th', numpyro.distributions.ImproperUniform(numpyro.distributions.constraints.real_vector, (), (size,)))
        numpyro.factor('lp', -nlp(th, yj, Dj)[0])
    from scipy.optimize import minimize
    t0 = time.time(); m = MCMC(NUTS(model, init_strategy=numpyro.infer.init_to_value(values={'th': jnp.zeros(size).at[Bm['sl']['pi']].set(jnp.asarray(post).ravel()).at[Bm['sl']['ltau']].set(np.log(0.1)).at[Bm['sl']['lom']].set(np.log(0.3)).at[Bm['sl']['lsd']].set(jnp.log(jnp.asarray(sd0)))})), num_warmup=400, num_samples=600, num_chains=2, chain_method='sequential', progress_bar=False)
    m.run(jax.random.PRNGKey(ci)); th = np.asarray(m.get_samples()['th']); sec = time.time() - t0
    ess = numpyro.diagnostics.effective_sample_size(np.asarray(m.get_samples(group_by_chain=True)['th']))[Bm['sl']['pi']].min()
    P = th[:, Bm['sl']['pi']].reshape(len(th), U, 2); names = [t['name'] for t in T]
    mm = [i for i, t in enumerate(T) if t['group'] == 'mm']; hm = [i for i, t in enumerate(T) if t['group'] == 'hm']
    def a_vec(idx): a = np.zeros(2 * U); a[[2 * i for i in idx]] = 1 / len(idx); return a
    for nm, idx in (('mouse_mito_4_mean', mm), ('human_mito_3_mean', hm), (names[mm[0]], [mm[0]]), (names[hm[1]], [hm[1]])):
        a = a_vec(idx); lm = a @ post.ravel(); lsd = np.sqrt(a @ cov @ a); x = P.reshape(len(th), -1) @ a
        print(f'{ci}\t{nm}\t{lm:.4f}\t{lsd:.4f}\t{x.mean():.4f}\t{x.std():.4f}\t{lsd / x.std():.2f}\t{ess:.0f}\t{sec:.0f}', flush=True)
