#!/usr/bin/env python3
"""GSE198229：リード名の機器・実行・フローセル・レーン、インデックス、リード長、アダプター、品質を 20 万スポットの抜き出しから数える。
使い方: python3 -I pipeline/06b_batch_table.py > pipeline/qc/GSE198229_batch/batch_table.tsv"""
import csv, sys, os
from collections import Counter
D = 'pipeline/qc/GSE198229_batch/sub'
man = [l.rstrip('\n').split('\t') for l in open('pipeline/manifests/GSE198229.tsv') if not l.startswith('#')]
AD = {'truseq': 'AGATCGGAAGAGC', 'nextera': 'CTGTCTCTTATACACATCT', 'polyA20': 'A' * 20, 'polyG20': 'G' * 20}
print('\t'.join(['run', 'gsm', 'strain', 'instrument', 'run_number', 'flowcell', 'lanes', 'index_type', 'read_len_r1', 'read_len_r2', 'n_spots'] + [f'pct_r1_{k}' for k in AD] + [f'pct_r2_{k}' for k in AD] + ['pct_r1_truseq_before100', 'meanQ_r1_1_50', 'meanQ_r1_101_150', 'meanQ_r2_1_50', 'meanQ_r2_101_150', 'pct_r2_last50_meanQ_lt20', 'pct_N_r2']))
for m in man:
    run, gsm, strain = m[1], m[2], m[-1]; out = {}
    for ri in (1, 2):
        ids, lens, ad, n = Counter(), Counter(), Counter(), 0; early = 0; q1 = q3 = 0.0; lowq = 0; nN = 0; nb = 0; idx = Counter(); lanes = set()
        with open(f'{D}/{run}_{ri}.fastq') as f:
            while True:
                h = f.readline()
                if not h: break
                s = f.readline().strip(); f.readline(); q = f.readline().strip(); n += 1
                p = h[1:].split('/')[0].split(':'); ids[tuple(p[:3])] += 1; lanes.add(p[3]); bc = h.strip().split('bc=')[-1]; idx['dual' if '+' in bc else 'single'] += 1
                lens[len(s)] += 1
                for k, a in AD.items():
                    if a in s: ad[k] += 1
                i = s.find(AD['truseq'])
                if 0 <= i < 100: early += 1
                if n % 20 == 0:
                    qq = [ord(c) - 33 for c in q]; q1 += sum(qq[:50]) / 50; t = qq[100:150]; q3 += sum(t) / max(len(t), 1); lowq += (sum(t) / max(len(t), 1) < 20); nb += 1
                nN += s.count('N')
        out[ri] = dict(ids=ids, lens=lens, ad=ad, n=n, early=early, q1=q1 / nb, q3=q3 / nb, lowq=lowq / nb, nN=nN / (n * 150), idx=idx, lanes=lanes)
    a, b = out[1], out[2]; (ins, rn, fc), _ = a['ids'].most_common(1)[0]
    assert len(a['ids']) == 1, a['ids']
    print('\t'.join(map(str, [run, gsm, strain, ins, rn, fc, ','.join(sorted(a['lanes'])), '/'.join(sorted(a['idx'])), '/'.join(map(str, sorted(a['lens']))), '/'.join(map(str, sorted(b['lens']))), a['n']] + ['%.2f' % (100 * a['ad'][k] / a['n']) for k in AD] + ['%.2f' % (100 * b['ad'][k] / b['n']) for k in AD] + ['%.2f' % (100 * a['early'] / a['n']), '%.1f' % a['q1'], '%.1f' % a['q3'], '%.1f' % b['q1'], '%.1f' % b['q3'], '%.1f' % (100 * b['lowq']), '%.3f' % (100 * b['nN'])])))
