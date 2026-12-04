#!/usr/bin/env python3
"""第 9 版（1 成分の設計、500 条件 × 300 反復）の要約。使い方: env/venv/bin/python sim/summarize_one_v9.py"""
import sys, numpy as np, pandas as pd
base = 'sim/results/one_v9'; d = pd.read_csv(base + '.tsv', sep='\t'); pd.set_option('display.width', 250, 'display.max_columns', 60, 'display.max_rows', 300, 'display.float_format', '{:.3f}'.format)
print(len(d), 'conditions; reps_ok', d.reps_ok.min(), '-', d.reps_ok.max()); GN = ['Chchd10', 'Cox10', 'Twinkle', 'Polg']; PAR = ['rho', 'latent', 'effect', 'specific', 'a_sd', 'var_mult', 'pi_h', 'conserved', 'a_myotube', 'b_mito', 'b_human', 'delta_n', 'b_ex']
Q = []
for k, g in enumerate(GN): Q += [(f'1 {g}', 'cover', f'loo{k}_A_cover', '抜いたグループの係数'), (f'1 {g}', 'fp', f'loo{k}_B0_pos', '固有の変化だけの世界で下限 > 0'), (f'1 {g}', 'fp_other', f'loo{k}_B_pos', 'c はなく n を全グループが持つ世界で下限 > 0'), (f'1 {g}', 'power', f'loo{k}_A_pos', '下限 > 0')]
Q += [('1 判定', 'fp', 'p1_B0_rule3', '固有の変化だけの世界で 4 中 3 以上'), ('1 判定', 'fp_other', 'p1_B_rule3', 'c はなく n だけ共有する世界で 4 中 3 以上'), ('1 判定', 'power', 'p1_A_rule3', '4 中 3 以上'),
      ('2', 'cover', 'hm_A_cover', '3 コホートの統合'), ('2', 'fp', 'hm_Z_pos', 'c も n も持たない'), ('2', 'fp_other', 'hm_A0_pos', 'c は持たず n だけ持つ'), ('2', 'power', 'hm_A_pos', '下限 > 0'), ('2', 'power', 'p2_A_pos_and_sign', '下限 > 0 かつ GSE18715 なしでも正'),
      ('2（GSE18715 なし）', 'cover', 'hm_no18715_A_cover', '2 コホートの統合'), ('2（GSE18715 なし）', 'power', 'hm_no18715_A_pos', '下限 > 0'),
      ('3', 'cover', 'ic_A_cover', '内部対比'), ('3', 'cover', 'ic_A0_cover', '内部対比（c の差なし、n の差あり）'), ('3', 'fp', 'ic_Z_pos', 'c の差も n の差もない'), ('3', 'fp_other', 'ic_A0_pos', 'c の差はなく n の差だけある（全条件）'), ('3', 'power', 'ic_A_pos', '下限 > 0'),
      ('5', 'cover', 'dmd_A_cover', 'DMD 3 件の統合（mdx の成分）'), ('5', 'fp', 'dmd_A0_pos', '係数 0'), ('5', 'power', 'dmd_A_pos', '下限 > 0'),
      ('6', 'cover', 'myo_A_cover', '筋管 3 阻害剤の統合'), ('6', 'fp', 'myo_A0_pos', '係数 0'), ('6', 'fp_other', 'myo_N_pos', 'c は持たず n を 0.5 持つ'), ('6', 'power', 'myo_A_pos', '下限 > 0'),
      ('7', 'cover', 'ex_A_cover', '運動（c も n も持たない）'), ('7', 'power', 'ex_A_lt03', 'c も n も持たないとき上限 < 0.3'), ('7', 'fp', 'ex_E3_lt03_truth_ge03', '真値 0.3 以上（c の係数 0.3）で上限 < 0.3'), ('7', 'fp', 'ex_E5_lt03_truth_ge03', '同（c の係数 0.5）'), ('7', 'cover', 'ex_N_cover', '運動（n だけ持つ）'), ('7', 'other', 'ex_N_lt03', 'n だけ持つとき上限 < 0.3（成立と判定）'), ('7', 'other', 'ex_N_pos', 'n だけ持つとき下限 > 0')]
rows = []; fails = []
for p, kind, col, label in Q:
    x = d[col]; bad = (x < 0.90) if kind == 'cover' else (x > 0.10) if kind == 'fp' else pd.Series(False, index=d.index); nm = col.rsplit('_', 1)[0] if kind in ('cover',) else None
    rows.append(dict(prediction=p, kind=kind, quantity=label, column=col, min=x.min(), q05=x.quantile(0.05), median=x.median(), mean=x.mean(), q95=x.quantile(0.95), max=x.max(), n_out=int(bad.sum()) if kind in ('cover', 'fp') else np.nan))
    for i in d.index[bad]: fails.append(dict(d.loc[i, ['cond'] + PAR + ['platform']], prediction=p, kind=kind, column=col, value=x[i]))
t = pd.DataFrame(rows); t.to_csv(base + '_summary.tsv', sep='\t', index=False, float_format='%.3f'); print(t.drop(columns='column').to_string(index=False))
f = pd.DataFrame(fails); f.to_csv(base + '_fail_conditions.tsv', sep='\t', index=False, float_format='%.3f')
if len(f): print('\n基準を外れた条件:'); print(f.groupby(['prediction', 'kind', 'column']).agg(n=('cond', 'size'), worst=('value', 'min'), worst_max=('value', 'max'), **{k: (k, 'median') for k in PAR}).to_string()); print('全条件の中央値:', d[PAR].median().round(2).to_dict())
print('\n再標本化で係数が出なかった割合（平均／最大）:'); 
for nm in ['loo%d_A' % k for k in range(4)] + ['loo%d_B' % k for k in range(4)] + ['loo%d_B0' % k for k in range(4)] + ['hm_A', 'hm_Z', 'ic_A', 'dmd_A', 'myo_A', 'ex_A']: print(f'  {nm}: {d[nm + "_fail"].mean():.4f}／{d[nm + "_fail"].max():.4f}   区間が無限の割合 {d[nm + "_inf"].mean():.4f}')
# 「c と相関する別の成分」: 予測 3 と 7
print('\n== 予測 3: c の差はなく n の差（delta_n）だけがあるときに「下限 > 0」とする割合（delta_n × b_mito × ρ）')
d['dn_bin'] = pd.cut(d.delta_n, [-0.5, -0.25, -0.1, 0.1, 0.25, 0.5], include_lowest=True); d['rho_bin'] = pd.cut(d.rho, [0, 0.3, 0.6, 0.9], include_lowest=True); d['bm_bin'] = pd.cut(d.b_mito, [0, 0.33, 0.67, 1.0], include_lowest=True)
print(d.groupby('dn_bin', observed=True)[['ic_A0_pos', 'ic_A0_neg', 'ic_A0_lt03', 'ic_A0_truth', 'ic_A0_cover']].mean().to_string()); x = d[d.delta_n > 0.1].groupby(['bm_bin', 'rho_bin'], observed=True).ic_A0_pos.agg(['mean', 'max', 'size']); print('delta_n > 0.1 の条件:'); print(x.to_string())
print('\n== 予測 2: c は持たず n だけ持つ（b_human）ときに「下限 > 0」とする割合'); d['bh_bin'] = pd.cut(d.b_human, [0, 0.25, 0.5, 0.75, 1.0], include_lowest=True); print(d.groupby('bh_bin', observed=True)[['hm_A0_pos', 'hm_A0_truth', 'hm_A0_lt03']].mean().to_string()); print(d.groupby(['bm_bin', 'rho_bin'], observed=True).hm_A0_pos.mean().unstack().to_string())
print('\n== 予測 7: 運動が n だけ持つ（係数 b_ex）とき'); d['bex_bin'] = pd.cut(d.b_ex, [-0.5, -0.25, -0.1, 0.1, 0.25, 0.5], include_lowest=True); print(d.groupby('bex_bin', observed=True)[['ex_N_truth', 'ex_N_lt03', 'ex_N_pos', 'ex_N_neg', 'ex_N_cover']].mean().to_string())
print('真値（回帰で定義）が 0.3 以上の条件での「上限 < 0.3」の割合: 最大 %.3f（条件数 %d）' % (d[d.ex_N_truth >= 0.3].ex_N_lt03.max() if (d.ex_N_truth >= 0.3).any() else float('nan'), int((d.ex_N_truth >= 0.3).sum())))
print('\n== 検出力: ヒトの係数ごと（最小／平均）'); b = pd.cut(d.pi_h, [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.6], include_lowest=True); x = d.groupby(b, observed=True)[['hm_A_pos', 'hm_no18715_A_pos', 'ic_A_pos']].agg(['min', 'mean']); print(x.to_string()); x.to_csv(base + '_power_by_pi_h.tsv', sep='\t', float_format='%.3f')
print('予測 3 の検出力（delta_n ごと。n の差が負だと c の差を打ち消す）:'); print(d.groupby('dn_bin', observed=True).ic_A_pos.agg(['min', 'mean']).to_string())
for k in ('a_sd', 'specific', 'b_mito', 'rho'): x = d.groupby(pd.qcut(d[k], 4), observed=True)[[c for _, kk, c, _ in Q if kk == 'cover']].mean().T; x.to_csv(f'{base}_by_{k}.tsv', sep='\t', float_format='%.3f'); print(f'\n== 被覆率の平均（4 分位）: {k}'); print(x.to_string())
print('\n偏り（推定値の中央値 ÷ 真値）:')
for nm in ['loo%d_A' % k for k in range(4)] + ['hm_A', 'ic_A', 'myo_A', 'dmd_A']: r = d[f'{nm}_est_median'] / d[f'{nm}_truth']; print(f'  {nm}: {r.quantile(0.02):.2f}-{r.quantile(0.98):.2f} (mean {r.mean():.2f})')
print('ĉ の信頼性 %.2f-%.2f、ĉ と真の信号の相関 %.2f-%.2f、sec/rep %.2f' % (d.rel_c.min(), d.rel_c.max(), d.corr_c_truth.min(), d.corr_c_truth.max(), d.sec.mean()))
