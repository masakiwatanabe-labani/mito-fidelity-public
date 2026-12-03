#!/usr/bin/env python3
"""本番と同じ 500 条件 × 50 反復（区間の候補の確認）の要約。使い方: env/venv/bin/python sim/summarize_main_sub.py"""
import pandas as pd, numpy as np, json
d = pd.read_csv('sim/results_v2/main_sub.tsv', sep='\t'); pd.set_option('display.width', 250, 'display.max_columns', 60, 'display.float_format', '{:.2f}'.format)
print(len(d), 'conditions; reps_ok', d.reps_ok.min(), '-', d.reps_ok.max()); print(json.load(open('sim/results_v2/main_sub.timing.json')))
M = ['analytic', 'perm', 'boot2_pct', 'boot2_basic', 'boot2_norm', 'bayes_normal']
rows = []
for m in M:
    for k in ['P1_null', 'P2_null', 'P3m_null', 'P3h_null', 'P5_null', 'P1_alt', 'P2_alt', 'P3m_alt', 'P3h_alt', 'P5_alt'] + [f'cover_{q}' for q in ('m0_A', 'h1_A', 'mm_A', 'hm_A', 'ic_A', 'hdn_A', 'mm_B', 'hm_B')] + [f'width_{q}' for q in ('mm_A', 'hm_A', 'ic_A')]:
        c = f'{m}_{k}'
        if c in d: x = d[c]; rows.append(dict(method=m, quantity=k, min=x.min(), mean=x.mean(), median=x.median(), max=x.max(), frac_cond_ge090=(x >= 0.90).mean() if 'cover' in k else np.nan, frac_cond_le005=(x <= 0.05).mean() if 'null' in k else np.nan))
t = pd.DataFrame(rows); t.to_csv('sim/results_v2/main_sub_summary.tsv', sep='\t', index=False, float_format='%.3f'); print(t.to_string(index=False))
print('\nfailed resamples (boot2):', d.boot2_frac_failed.describe()[['mean', 'max']].to_dict(), ' bayes fail:', d.bayes_normal_fail.max())
print('sec per rep: boot', d.sec_boot.mean().round(2), 'bayes', d.sec_bayes_normal.mean().round(2))
for keys in (['rho'], ['twobytwo', 'effect'], ['latent'], ['pi_d']):
    cols = [f'{m}_{k}' for m in ('boot2_pct', 'bayes_normal') for k in ('P1_null', 'P2_null', 'P3h_null', 'P5_null', 'P2_alt', 'P3h_alt', 'cover_mm_A', 'cover_hm_A', 'cover_ic_A', 'cover_hdn_A')]
    x = d.groupby(keys)[cols].mean(); x.columns = [c.replace('boot2_pct', 'b2').replace('bayes_normal', 'bn').replace('cover', 'cv') for c in x.columns]; print('\n== mean by', keys); print(x.to_string())
    x.to_csv(f'sim/results_v2/main_sub_summary_by_{"_".join(keys)}.tsv', sep='\t', float_format='%.3f')
