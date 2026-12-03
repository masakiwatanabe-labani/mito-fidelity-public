#!/usr/bin/env python3
"""PRJEB73353：導入遺伝子に固有の配列を含む cDNA 側のリードを数える。
junction = Twnk の 3' 端と BamHI 部位＋SV40 ポリ A 配列のつなぎ目（リードから読んだ配列。内在の Twnk にもマウスのゲノムの Twnk 座位にもない）
sv40     = つなぎ目のすぐ下流の SV40 ポリ A 配列（Twnk を含まないリードも数える）
使い方: python3 -I pipeline/07b_transgene_count.py <run> <fastq>"""
import sys
run, fq = sys.argv[1], sys.argv[2]
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
M = {'junction': 'CCTCAGGGTGAAGATCCAGACATG', 'sv40': 'CAGACATGATAAGATACATTGATGAG', 'twnk_cds_end': 'GCCAGATACCTCCAAGTCCTCAGG'}
M = {k: (v, rc(v)) for k, v in M.items()}; c = dict.fromkeys(M, 0); n = 0
with open(fq) as f:
    for i, l in enumerate(f):
        if i % 4 != 1: continue
        n += 1
        for k, (a, b) in M.items():
            if a in l or b in l: c[k] += 1
print(run, n, c['junction'], c['sv40'], c['twnk_cds_end'], sep='\t')
