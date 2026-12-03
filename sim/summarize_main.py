#!/usr/bin/env python3
"""sim/results_v1/main.tsv を要約して、表（main_summary_*.tsv）と図（main_*.png）を同じ場所に書く。
使い方: env/venv/bin/python sim/summarize_main.py [sim/results_v1/main]"""
import sys, csv, collections
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
base = sys.argv[1] if len(sys.argv) > 1 else 'sim/results_v1/main'
R = list(csv.DictReader(open(base + '.tsv'), delimiter='\t'))
num = lambda r, k: float(r[k]) if r[k] not in ('', 'nan') else np.nan
def agg(keys, cols, filt=lambda r: True):
    g = collections.defaultdict(list)
    for r in R:
        if filt(r): g[tuple(r[k] for k in keys)].append(r)
    return {k: {c: float(np.nanmean([num(r, c) for r in v])) for c in cols} for k, v in sorted(g.items())}, {k: len(v) for k, v in g.items()}
def write(name, keys, cols, filt=lambda r: True):
    a, n = agg(keys, cols, filt)
    with open(f'{base}_summary_{name}.tsv', 'w') as fh:
        fh.write('\t'.join(keys + ['n_conditions'] + cols) + '\n')
        for k, v in a.items(): fh.write('\t'.join(list(k) + [str(n[k])] + [f'{v[c]:.3f}' for c in cols]) + '\n')
    return a
E = ('single', 'joint', 'eiv')
main_block = lambda r: r['conserved'] == '0.8000'
# 1) 偏りと被覆（成分間相関ごと、推定法ごと）
cols = ['cor_d', 'cor_n', 'rel_d', 'rel_n'] + [f'{e}_{t}_{m}' for e in E for t in ('m0', 'h_rnaseq') for m in ('ratio', 'cover')] + [f'{e}_m0_fail' for e in ('joint', 'eiv')] + [f'{e}_h_rnaseq_fail' for e in ('joint', 'eiv')]
bias = write('bias_coverage_by_rho', ['rho', 'latent'], cols, main_block)
write('bias_coverage_by_design', ['twobytwo', 'effect', 'latent'], cols, main_block)
# 2) 予測ごとの検出力と偽陽性率（成分間相関 × 潜在因子 × 推定法）
pc = []
for e in E:
    pc += [f'{e}_P1_fe_alt_sig', f'{e}_P1_fe_null_sig', f'{e}_P1_t_alt_sig', f'{e}_P1_t_null_sig', f'{e}_P2_sign_alt', f'{e}_P2_sign_null', f'{e}_P2_fe_ci_alt', f'{e}_P2_fe_ci_null', f'{e}_P2_t_ci_alt', f'{e}_P2_t_ci_null',
           f'{e}_P3m_specific_sig', f'{e}_P3m_shared_sig', f'{e}_P3h_specific_sig', f'{e}_P3h_shared_sig']
    if e != 'single': pc += [f'{e}_P5_fe_alt_sig', f'{e}_P5_fe_null_sig', f'{e}_P5_t_alt_sig', f'{e}_P5_t_null_sig']
pc += ['joint_P3h_specific_perm_sig', 'joint_P3h_shared_perm_sig']
pw = write('predictions_by_rho', ['rho', 'latent'], pc, main_block)
write('predictions_by_rho_contam', ['rho', 'latent', 'contamination'], pc, main_block)
write('predictions_by_pid', ['pi_d', 'latent'], pc, main_block)
write('predictions_by_pid_effect_2x2', ['pi_d', 'effect', 'twobytwo', 'latent'], pc, main_block)
write('predictions_conserved', ['conserved', 'pi_d', 'latent'], pc, lambda r: r['twobytwo'] == '6-6-6-6' and r['contamination'] == '0.0000')
# 3) 図
rhos = sorted({r['rho'] for r in R}); lats = sorted({r['latent'] for r in R}); x = [float(v) for v in rhos]
fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for a, lat in zip(ax, lats):
    for e, c in zip(E, ('#888888', '#d95f02', '#1b9e77')):
        a.plot(x, [bias[(rh, lat)][f'{e}_m0_ratio'] for rh in rhos], '-o', color=c, label=f'{e}（マウス RNA-seq 6 対 6）' if 0 else e)
        a.plot(x, [bias[(rh, lat)][f'{e}_h_rnaseq_ratio'] for rh in rhos], '--s', color=c, alpha=.6)
    a.axhline(1, color='k', lw=.6); a.set_title(f'latent factor fraction = {float(lat):g}'); a.set_xlabel('correlation between components (rho)')
ax[0].set_ylabel('estimate / truth of pi_d  (solid: mouse 6v6, dashed: human 4v8)'); ax[0].legend(title='estimator'); fig.tight_layout(); fig.savefig(base + '_bias_by_rho.png', dpi=150); plt.close(fig)
def panel(title, series, fname, ylabel='proportion'):
    fig, ax = plt.subplots(1, len(lats), figsize=(5 * len(lats), 4), sharey=True, squeeze=False)
    for a, lat in zip(ax[0], lats):
        for lab, col, style, color in series: a.plot(x, [pw[(rh, lat)][col] for rh in rhos], style, color=color, label=lab)
        a.axhline(0.05, color='k', lw=.6, ls=':'); a.set_ylim(-0.02, 1.02); a.set_title(f'{title} | latent = {float(lat):g}'); a.set_xlabel('rho')
    ax[0][0].set_ylabel(ylabel); ax[0][0].legend(fontsize=7); fig.tight_layout(); fig.savefig(base + fname, dpi=150); plt.close(fig)
panel('P1 mouse mito pooled > 0', [('eiv FE power', 'eiv_P1_fe_alt_sig', '-o', '#1b9e77'), ('eiv FE false positive', 'eiv_P1_fe_null_sig', '--o', '#1b9e77'), ('eiv t power', 'eiv_P1_t_alt_sig', '-s', '#7570b3'), ('eiv t false positive', 'eiv_P1_t_null_sig', '--s', '#7570b3'),
       ('joint FE power', 'joint_P1_fe_alt_sig', '-^', '#d95f02'), ('joint FE false positive', 'joint_P1_fe_null_sig', '--^', '#d95f02')], '_P1.png')
panel('P2 human mito pooled > 0', [('eiv sign-only power', 'eiv_P2_sign_alt', '-o', '#1b9e77'), ('eiv sign-only false positive', 'eiv_P2_sign_null', '--o', '#1b9e77'), ('eiv FE CI power', 'eiv_P2_fe_ci_alt', '-s', '#7570b3'), ('eiv FE CI false positive', 'eiv_P2_fe_ci_null', '--s', '#7570b3'),
       ('eiv t CI power', 'eiv_P2_t_ci_alt', '-^', '#d95f02'), ('eiv t CI false positive', 'eiv_P2_t_ci_null', '--^', '#d95f02')], '_P2.png')
panel('P3 specificity', [('mouse eiv power', 'eiv_P3m_specific_sig', '-o', '#1b9e77'), ('mouse eiv false positive', 'eiv_P3m_shared_sig', '--o', '#1b9e77'), ('human internal eiv power', 'eiv_P3h_specific_sig', '-s', '#7570b3'), ('human internal eiv false positive', 'eiv_P3h_shared_sig', '--s', '#7570b3'),
       ('human internal label-perm power', 'joint_P3h_specific_perm_sig', '-^', '#d95f02'), ('human internal label-perm false positive', 'joint_P3h_shared_perm_sig', '--^', '#d95f02')], '_P3.png')
panel('P5 dystrophy pi_n > 0', [('eiv FE power', 'eiv_P5_fe_alt_sig', '-o', '#1b9e77'), ('eiv FE false positive', 'eiv_P5_fe_null_sig', '--o', '#1b9e77'), ('eiv t power', 'eiv_P5_t_alt_sig', '-s', '#7570b3'), ('eiv t false positive', 'eiv_P5_t_null_sig', '--s', '#7570b3')], '_P5.png')
# ヒトの検出力 対 真の係数
a, _ = agg(['pi_d', 'latent', 'effect'], pc, lambda r: main_block(r) and r['twobytwo'] == '6-6-6-6')
pids = sorted({r['pi_d'] for r in R}, key=float); fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for axx, lat in zip(ax, lats):
    for eff, ls in zip(sorted({r['effect'] for r in R}), ('-', '--')):
        for lab, col, color in (('P2 FE CI', 'eiv_P2_fe_ci_alt', '#7570b3'), ('P2 t CI', 'eiv_P2_t_ci_alt', '#d95f02'), ('P3 human internal', 'eiv_P3h_specific_sig', '#1b9e77'), ('P3 human label-perm', 'joint_P3h_specific_perm_sig', '#e7298a')):
            axx.plot([float(p) for p in pids], [a[(p, lat, eff)][col] for p in pids], ls + 'o', color=color, label=f'{lab}, loading SD {float(eff):g}')
    axx.axhline(0.8, color='k', lw=.6, ls=':'); axx.set_title(f'human power vs true pi_d | latent = {float(lat):g}'); axx.set_xlabel('true pi_d')
ax[0].set_ylabel('power'); ax[0].legend(fontsize=6); fig.tight_layout(); fig.savefig(base + '_human_power_by_pid.png', dpi=150); plt.close(fig)
print('written:', base + '_summary_*.tsv and figures')
