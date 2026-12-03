#!/usr/bin/env python3
"""新設計（loo_sim.py）の結果の要約。使い方: env/venv/bin/python sim/summarize_loo.py sim/results/loo_intervals [group keys...]"""
import sys, pandas as pd, numpy as np
base = sys.argv[1]; keys = sys.argv[2:]; d = pd.read_csv(base + '.tsv', sep='\t'); pd.set_option('display.width', 260, 'display.max_columns', 80, 'display.float_format', '{:.2f}'.format)
print(len(d), 'conditions; reps_ok', d.reps_ok.min(), '-', d.reps_ok.max())
Q = {'cover': [('loo_m_A', 'マウス 1 つ抜きの統合（予測 1）'), ('hm1_A', 'ヒト・ミト 1 データ'), ('hm_A', 'ヒト・ミトの統合（予測 2）'), ('ic_A', '内部対比（予測 3 ヒト）'), ('spec_m_A', 'マウスの差（予測 3 マウス）'), ('myo_A', '筋管（予測 6）'), ('ex_A', '運動（予測 7、真値 0）'), ('hdn_A', '非特異的傷害成分・DMD 統合（予測 5）')],
     'null_pos': [('loo_m_B', '予測 1：共通成分がない世界'), ('hm_A0', '予測 2：ヒトの係数 0'), ('hm_B', '予測 2：共通成分がない世界'), ('ic_A0', '予測 3 ヒト：差が 0'), ('spec_m_C', '予測 3 マウス：非ミトも同じだけ持つ世界'), ('loo_n_A', '非ミトの 1 つ抜き（係数 0）'), ('hdn_A0', '予測 5：係数 0'), ('myo_A0', '予測 6：係数 0'), ('ex_A', '予測 7：運動（係数 0）を正と判定')],
     'power': [('loo_m_A', '予測 1'), ('hm_A', '予測 2'), ('hm_no18715_A', '予測 2（GSE18715 なし）'), ('ic_A', '予測 3 ヒト'), ('spec_m_A', '予測 3 マウス'), ('hdn_A', '予測 5'), ('myo_A', '予測 6')]}
rows = []
for kind, lst in Q.items():
    for nm, label in lst:
        for m in ('boot', 'an', 'comb'):
            c = f'{nm}_{m}_' + ('cover' if kind == 'cover' else 'pos')
            if c not in d: continue
            x = d[c]; rows.append(dict(kind=kind, quantity=label, method=m, min=x.min(), mean=x.mean(), max=x.max(), frac_ge090=(x >= 0.90).mean() if kind == 'cover' else np.nan, n_gt010=int((x > 0.10).sum()) if kind == 'null_pos' else np.nan, width=d[f'{nm}_{m}_width'].replace(np.inf, np.nan).median(), frac_inf=d[f'{nm}_{m}_inf'].mean()))
t = pd.DataFrame(rows); t.to_csv(base + '_summary.tsv', sep='\t', index=False, float_format='%.3f'); print(t.to_string(index=False))
print('\n偏り（推定値の中央値 ÷ 真値）:'); 
for nm in ('loo_m_A', 'hm_A', 'ic_A', 'myo_A', 'hdn_A'): r = d[f'{nm}_est_median'] / d[f'{nm}_truth']; print(f'  {nm}: {r.min():.2f}-{r.max():.2f} (mean {r.mean():.2f})')
print('再標本化で係数が出なかった割合（A の世界、予測 1）: mean %.3f max %.3f; B の世界: mean %.3f' % (d.loo_m_A_boot_fail.mean(), d.loo_m_A_boot_fail.max(), d.loo_m_B_boot_fail.mean()))
print('ĉ と真の共通成分の相関 %.2f-%.2f; 1 つ抜きどうしの相関 A %.2f-%.2f, B %.2f-%.2f; 信頼性 A %.2f-%.2f, B %.2f-%.2f' % (d.corr_c.min(), d.corr_c.max(), d.corr_loo_pairs.min(), d.corr_loo_pairs.max(), d.corr_loo_pairs_B.min(), d.corr_loo_pairs_B.max(), d.rel_c_A.min(), d.rel_c_A.max(), d.rel_c_B.min(), d.rel_c_B.max()))
print('sec per rep %.2f' % d.sec.mean())
if [c for c in d if c.startswith('bayes_')]:
    print('\n階層ベイズ:'); b = d[[c for c in d if c.startswith('bayes_') and c.split('_')[-1] in ('cover', 'pos', 'fail', 'width')]]; print(b.agg(['min', 'mean', 'max']).T.to_string())
    for c in [c for c in d if c.startswith('bayes_') and c.endswith('_cover')]: print(c, 'frac conditions >= 0.90: %.2f' % (d[c] >= 0.90).mean())
P = ['loo_m_A_boot_cover', 'loo_m_A_an_cover', 'loo_m_A_comb_cover', 'hm_A_boot_cover', 'hm_A_an_cover', 'hm_A_comb_cover', 'ic_A_an_cover', 'loo_m_B_boot_pos', 'loo_m_B_an_pos', 'loo_m_B_comb_pos', 'hm_A0_boot_pos', 'hm_A0_an_pos', 'hm_A0_comb_pos', 'ic_A0_an_pos', 'ic_A0_comb_pos', 'spec_m_C_comb_pos', 'hm_A_an_pos', 'hm_A_comb_pos', 'ic_A_an_pos', 'ic_A_comb_pos', 'corr_c', 'corr_loo_pairs', 'corr_loo_pairs_B', 'rel_c_A', 'rel_c_B']
P = [c for c in P if c in d]
for k in keys or ['latent', 'effect', 'specific', 'rho', 'a_sd', 'var_mult', 'n_groups', 'platform']:
    ks = k.split(',')
    if all(d[x].nunique() > 1 for x in ks):
        x = d.groupby(ks)[P].mean(); x.columns = [c.replace('_cover', '_cv').replace('loo_m', 'L').replace('corr_', 'r_') for c in x.columns]; print(f'\n== mean by {k}'); print(x.to_string()); x.to_csv(f'{base}_summary_by_{"_".join(ks)}.tsv', sep='\t', float_format='%.3f')
