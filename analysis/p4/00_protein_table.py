#!/usr/bin/env python3
"""PXD020181（Hathazi 2020、Dataset EV2）のタンパク質の表から、患者 3 対 対照 3 の log2 の比を作る（副次解析。記述のみ）。
正規化した値（Normalized abundance）の群の平均を使う。0 があるので log2((患者の平均 + 1) ÷ (対照の平均 + 1))。UniProt の受入番号 → 遺伝子記号は HGNC の表（1 つの記号だけに対応するもの）。"""
import pandas as pd, numpy as np, os
x = pd.read_excel('meta/agent_v6_proteome/dl_hathazi/ev/EMBJ-39-e105364-s004.xls', sheet_name=0, header=None)
assert x.iloc[0, 9] == 'Normalized abundance' and x.iloc[1, 9] == 'cox' and x.iloc[1, 12] == 'ctrl' and x.iloc[0, 15] == 'Raw abundance'
d = x.iloc[3:]; acc = d[0].astype(str).str.split(';').str[0]; cox = d[[9, 10, 11]].astype(float).mean(1); ctl = d[[12, 13, 14]].astype(float).mean(1)
h = pd.read_csv('meta/gene_sets/modules/hgnc_complete_set.txt', sep='\t', dtype=str); h = h[h.status == 'Approved'].dropna(subset=['uniprot_ids']); u = h.assign(u=h.uniprot_ids.str.split('|')).explode('u'); u = u[~u.u.duplicated(keep=False)].set_index('u').symbol
o = pd.DataFrame(dict(accession=acc.values, human_symbol=acc.map(u).values, log2_ratio=np.log2((cox.values + 1) / (ctl.values + 1)))); n = len(o); o = o.dropna(subset=['human_symbol']).drop_duplicates('human_symbol')
os.makedirs('analysis/p4/real', exist_ok=True); o.to_csv('analysis/p4/real/protein_log2_ratio.tsv', sep='\t', index=False, float_format='%.4f'); print(f'タンパク質 {n}、記号が付いたもの {len(o)}')
