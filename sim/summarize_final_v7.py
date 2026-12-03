#!/usr/bin/env python3
"""第 7 版「区間の最終確認」（500 条件 × 300 反復）の要約。使い方: env/venv/bin/python sim/summarize_final_v7.py [sim/results/loo_final_v7]
出力: <base>_summary.tsv（予測ごとの被覆率・偽陽性率・検出力）、<base>_fail_conditions.tsv（基準を外れた条件）、<base>_by_<param>.tsv（パラメータの 4 分位ごと）。"""
import sys, numpy as np, pandas as pd
base = sys.argv[1] if len(sys.argv) > 1 else 'sim/results/loo_final_v7'; d = pd.read_csv(base + '.tsv', sep='\t'); pd.set_option('display.width', 250, 'display.max_columns', 60, 'display.max_rows', 300, 'display.float_format', '{:.3f}'.format)
print(len(d), 'conditions; reps_ok', d.reps_ok.min(), '-', d.reps_ok.max()); GN = ['Chchd10', 'Cox10', 'Twinkle', 'Polg']; PAR = ['rho', 'latent', 'effect', 'specific', 'a_sd', 'var_mult', 'pi_h', 'conserved', 'a_myotube']
# (予測, 種類, 列, 説明)。種類: cover（基準 0.90 以上）、fp（基準 0.10 以下）、power
Q = []
for k, g in enumerate(GN):
    Q += [(f'1 {g}', 'cover', f'loo_m{k}_A_comb_cover', '抜いたグループの係数'), (f'1 {g}', 'fp', f'loo_m{k}_B_comb_pos', '共通成分がない世界で下限 > 0'), (f'1 {g}', 'power', f'loo_m{k}_A_comb_pos', '共通成分がある世界で下限 > 0')]
Q += [('1 判定', 'fp', 'p1_B_comb_rule3', '共通成分がない世界で 4 グループ中 3 つ以上'), ('1 判定', 'power', 'p1_A_comb_rule3', '共通成分がある世界で 4 グループ中 3 つ以上'), ('1 判定（参考）', 'fp', 'p1_B_comb_rule_all', '共通成分がない世界で 4 つとも'), ('1 判定（参考）', 'power', 'p1_A_comb_rule_all', '共通成分がある世界で 4 つとも'),
      ('2', 'cover', 'hm_A_comb_cover', 'ヒト・ミト 3 コホートの統合'), ('2', 'fp', 'hm_A0_comb_pos', 'ヒトの係数 0'), ('2', 'fp', 'hm_B_comb_pos', '共通成分がない世界'), ('2', 'power', 'hm_A_comb_pos', '下限 > 0'), ('2', 'power', 'p2_A_comb_pos_and_sign', '下限 > 0 かつ GSE18715 なしでも正'), ('2', 'fp', 'p2_A0_comb_pos_and_sign', '同（ヒトの係数 0）'),
      ('2（GSE18715 なし）', 'cover', 'hm_no18715_A_comb_cover', '2 コホートの統合'), ('2（GSE18715 なし）', 'fp', 'hm_no18715_A0_comb_pos', 'ヒトの係数 0'), ('2（GSE18715 なし）', 'power', 'hm_no18715_A_comb_pos', '下限 > 0'),
      ('3', 'cover', 'ic_A_comb_cover', 'GSE43698 の内部対比'), ('3', 'fp', 'ic_A0_comb_pos', '差が 0'), ('3', 'power', 'ic_A_comb_pos', '下限 > 0'),
      ('5', 'cover', 'hdn_A_an_cover', 'DMD 3 件の統合（解析的な区間）'), ('5', 'fp', 'hdn_A0_an_pos', '係数 0'), ('5', 'power', 'hdn_A_an_pos', '下限 > 0'),
      ('6', 'cover', 'myo_A_comb_cover', '筋管 3 阻害剤の統合'), ('6', 'fp', 'myo_A0_comb_pos', '係数 0'), ('6', 'power', 'myo_A_comb_pos', '下限 > 0'),
      ('7', 'cover', 'ex_A_comb_cover', '運動（真の係数 0）'), ('7', 'power', 'ex_A_comb_lt03', '真の係数 0 で上限 < 0.3'), ('7', 'fp', 'ex_E3_comb_lt03_truth_ge03', '真値 0.3 以上（設定 0.3）で上限 < 0.3'), ('7', 'fp', 'ex_E5_comb_lt03_truth_ge03', '真値 0.3 以上（設定 0.5）で上限 < 0.3'), ('7', 'cover', 'ex_E3_comb_cover', '運動（設定 0.3）'), ('7', 'cover', 'ex_E5_comb_cover', '運動（設定 0.5）')]
rows = []; fails = []
for p, kind, col, label in Q:
    x = d[col]; bad = (x < 0.90) if kind == 'cover' else (x > 0.10) if kind == 'fp' else pd.Series(False, index=d.index)
    rows.append(dict(prediction=p, kind=kind, quantity=label, column=col, min=x.min(), q05=x.quantile(0.05), median=x.median(), mean=x.mean(), max=x.max(), n_conditions=int(x.notna().sum()), n_out=int(bad.sum()) if kind != 'power' else np.nan, width=d[col.replace('_cover', '_width')].replace(np.inf, np.nan).median() if kind == 'cover' else np.nan))
    for i in d.index[bad]: fails.append(dict(d.loc[i, ['cond'] + PAR + ['platform']], prediction=p, kind=kind, column=col, value=x[i]))
t = pd.DataFrame(rows); t.to_csv(base + '_summary.tsv', sep='\t', index=False, float_format='%.3f'); print(t.drop(columns='column').to_string(index=False))
f = pd.DataFrame(fails); f.to_csv(base + '_fail_conditions.tsv', sep='\t', index=False, float_format='%.3f')
print('\n基準を外れた条件（被覆率 < 0.90、偽陽性率 > 0.10）:', f.cond.nunique() if len(f) else 0, '条件')
if len(f):
    print(f.groupby(['prediction', 'kind', 'column']).agg(n=('cond', 'size'), worst=('value', lambda v: v.min() if v.name else v.min()), **{k: (k, 'median') for k in PAR}, rnaseq=('platform', lambda v: (v == 'rnaseq').mean())).to_string()); print('全条件の中央値:', d[PAR].median().round(3).to_dict(), 'rnaseq', (d.platform == 'rnaseq').mean())
# パラメータの 4 分位ごと
KEY = [c for _, k, c, _ in Q if k in ('cover', 'fp')] + ['p1_A_comb_rule3', 'hm_A_comb_pos', 'hm_no18715_A_comb_pos', 'ic_A_comb_pos', 'myo_A_comb_pos', 'ex_A_comb_lt03']
for k in PAR:
    x = d.groupby(pd.qcut(d[k], 4), observed=True)[KEY].mean().T; x.to_csv(f'{base}_by_{k}.tsv', sep='\t', float_format='%.3f')
x = d.groupby('platform')[KEY].mean().T; x.to_csv(f'{base}_by_platform.tsv', sep='\t', float_format='%.3f')
for k in ('a_sd', 'specific'): print(f'\n== 4 分位ごとの平均: {k}'); print(d.groupby(pd.qcut(d[k], 4), observed=True)[KEY].mean().T.to_string())
# 検出力: ヒトの係数、筋管の係数の区切りごと
b = pd.cut(d.pi_h, [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.6], include_lowest=True); print('\n== ヒトの係数ごとの検出力（最小／平均）'); x = d.groupby(b, observed=True)[['hm_A_comb_pos', 'p2_A_comb_pos_and_sign', 'hm_no18715_A_comb_pos', 'ic_A_comb_pos']].agg(['min', 'mean']); print(x.to_string()); x.to_csv(base + '_power_by_pi_h.tsv', sep='\t', float_format='%.3f')
b = pd.cut(d.a_myotube, [0.2, 0.3, 0.4, 0.5, 0.8], include_lowest=True); print('\n== 筋管の係数ごとの検出力'); x = d.groupby(b, observed=True)[['myo_A_comb_pos']].agg(['min', 'mean', 'size']); print(x.to_string()); x.to_csv(base + '_power_by_a_myotube.tsv', sep='\t', float_format='%.3f')
print('\n偏り（推定値の中央値 ÷ 真値）:')
for nm in ['loo_m%d_A' % k for k in range(4)] + ['hm_A', 'ic_A', 'myo_A', 'hdn_A']: r = d[f'{nm}_est_median'] / d[f'{nm}_truth']; print(f'  {nm}: {r.min():.2f}-{r.max():.2f} (mean {r.mean():.2f})')
print('運動の真値（回帰で定義）: 設定 0 → %.3f〜%.3f、設定 0.3 → %.2f〜%.2f（0.3 以上の反復の割合 平均 %.2f）、設定 0.5 → %.2f〜%.2f' % (d.ex_A_truth.min(), d.ex_A_truth.max(), d.ex_E3_truth.min(), d.ex_E3_truth.max(), d.ex_E3_truth_ge03_frac.mean(), d.ex_E5_truth.min(), d.ex_E5_truth.max()))
print('再標本化で係数が出なかった割合: A %.3f（最大 %.3f）、B %.3f; sec per rep %.2f' % (d.loo_m_A_boot_fail.mean(), d.loo_m_A_boot_fail.max(), d.loo_m_B_boot_fail.mean(), d.sec.mean()))
