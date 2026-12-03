#!/usr/bin/env python3
"""Lin 2024 (PMID 39379554) Dataset EV7（腓腹筋）・EV8（前脛骨筋）の ancova_testing_results から、
同論文の基準で DELE1 依存遺伝子のリストを作り直す（陽性対照）。
基準: ANCOVA の FDR < 0.05、かつ MutMTstress 対 Control が post hoc p < 0.05 で |log2 差| >= 1、
かつ MutMTstress 対 Dele1neg_MutMTstress が post hoc p < 0.05 で |log2 差| >= 1 で同符号（Dele1 KO で対照側へ戻る）。
この基準で論文の数（98、92、共通 69）と一致することを確認する。"""
import csv
def f(x):
    try: return float(x)
    except ValueError: return float('nan')
def sel(path):
    out = {}
    for r in csv.DictReader(open(path), delimiter='\t', quoting=csv.QUOTE_NONE):
        d1, p1 = f(r['PostHoc_MutMTstress_vs_Control_AdjMeanDiff']), f(r['PostHoc_MutMTstress_vs_Control_Pvalue'])
        d2, p2 = f(r['PostHoc_MutMTstress_vs_Dele1neg_MutMTstress_AdjMeanDiff']), f(r['PostHoc_MutMTstress_vs_Dele1neg_MutMTstress_Pvalue'])
        if f(r['ANCOVA_GROUP_FDR_CorrectedP']) < 0.05 and p1 < 0.05 and abs(d1) >= 1 and p2 < 0.05 and abs(d2) >= 1 and d1 * d2 > 0:
            out[r['Accession']] = (r['Symbol'], 'up' if d1 > 0 else 'down')
    return out
g = sel('meta/lin2024_suppl/tsv/EV7_gastro_ancova_testing_results.tsv'); t = sel('meta/lin2024_suppl/tsv/EV8_TA_ancova_testing_results.tsv')
assert (len(g), len(t), len(set(g) & set(t))) == (98, 92, 69), (len(g), len(t), len(set(g) & set(t)))
with open('prereg/positive_control/lin2024_dele1_dependent.tsv', 'w') as fh:
    fh.write('ensembl_gene_id\tsymbol\tin_gastrocnemius_98\tin_tibialis_anterior_92\tin_shared_69\tdirection_with_G58R_gastro\tdirection_with_G58R_TA\n')
    for a in sorted(set(g) | set(t), key=lambda a: (g.get(a) or t.get(a))[0]):
        fh.write('\t'.join([a, (g.get(a) or t.get(a))[0], str(int(a in g)), str(int(a in t)), str(int(a in g and a in t)), g.get(a, ('', 'NA'))[1], t.get(a, ('', 'NA'))[1]]) + '\n')
print('gastro', len(g), 'TA', len(t), 'shared', len(set(g) & set(t)), 'union', len(set(g) | set(t)), '| gastro up/down', sum(v[1] == 'up' for v in g.values()), sum(v[1] == 'down' for v in g.values()), '| TA up/down', sum(v[1] == 'up' for v in t.values()), sum(v[1] == 'down' for v in t.values()))
