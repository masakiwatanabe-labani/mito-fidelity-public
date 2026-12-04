#!/usr/bin/env python3
"""指示書 第 10 版 2 節: マウスの実測値の表（2 成分の設計、GSE156267 は組み直し）。シミュレーションの条件を実測値に近づけるための入力。
取り置きのデータは読まない。出力: analysis/v2/results/measured_values.tsv。使い方: env/venv/bin/python analysis/v2/03_measured_values.py"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, 'analysis'); import lib_components as L
C = {t: L.DS(t) for t in ['GSE273310', 'GSE224780', 'GSE199201', 'GSE18119', 'CRA022003', 'GSE21189', 'GSE156267_regrouped', 'GSE217928', 'GSE330085']}
GROUPS = {'Chchd10': ['GSE273310'], 'Cox10': ['GSE224780'], 'Twinkle': ['GSE199201', 'GSE18119'], 'Polg': ['CRA022003', 'GSE21189']}; NONP = ['GSE156267_regrouped', 'GSE217928', 'GSE330085']
u = None
for t in C: u = C[t].genes if u is None else u.intersection(C[t].genes)
U = u.sort_values(); M = L.Model(GROUPS, NONP, U, C); ch, vc, nh, vn = M.full(); rel = lambda m, v: 1 - v[:, 0].mean() / (m[:, 0] ** 2).mean()
res = M.loo(); rn = M.loo_nonp(); pc = [r['pi_c'] for r in res.values()]; rows = []
add = lambda k, v, note='': rows.append(dict(quantity=k, value=v, note=note))
add('解析に使う遺伝子', len(U)); add('傷害成分 n̂ の信頼性', round(rel(nh, vn), 3)); add('共通成分 ĉ の信頼性', round(rel(ch, vc), 3)); add('ĉ と n̂ の相関', round(float(np.corrcoef(ch[:, 0], nh[:, 0])[0, 1]), 3))
G = np.column_stack([g[:, 0] for g in M.GB]); N = np.column_stack([b[:, 0] for b in M.NB]); cg = np.corrcoef(G.T); cn = np.corrcoef(N.T)
add('ミトのグループの効果どうしの相関（6 組）', ' '.join(f'{cg[i, j]:.2f}' for i in range(4) for j in range(i)), '平均 %.2f' % np.mean([cg[i, j] for i in range(4) for j in range(i)]))
add('非ミトの 3 モデルの効果どうしの相関（3 組）', ' '.join(f'{cn[i, j]:.2f}' for i in range(3) for j in range(i)), '平均 %.2f' % np.mean([cn[i, j] for i in range(3) for j in range(i)]))
add('1 つ抜きの係数（Chchd10, Cox10, Twinkle, Polg）', ' '.join(f'{x:.2f}' for x in pc)); add('グループごとの係数の SD', round(float(np.std(pc, ddof=1)), 3), '平均 %.3f' % np.mean(pc))
for k, r in res.items():
    for t, (a, b, s, sp) in r['per_dataset'].items(): add(f'モデル固有の変動の割合: {k} {t}', round(sp, 3), f'π_c {a:.2f}, π_n {b:.2f}')
for t, r in rn.items(): add(f'モデル固有の変動の割合: 非ミト {t}', round(r['specific_frac'], 3), f"π_c {r['pi_c']:.2f}, π_n {r['pi_n']:.2f}")
for t in C: X = pd.read_csv(f'{L.EFF}/{t}/X.tsv', sep='\t', comment='#'); add(f'試料数: {t}', len(X)); add(f'効果の SD と測定誤差の SD の中央値: {t}', f"{C[t].fit.effect.loc[U].std():.3f} / {np.sqrt(C[t].fit['var'].loc[U]).median():.3f}")
T = pd.DataFrame(rows); T.to_csv('analysis/v2/results/measured_values.tsv', sep='\t', index=False); print(T.to_string(index=False))
