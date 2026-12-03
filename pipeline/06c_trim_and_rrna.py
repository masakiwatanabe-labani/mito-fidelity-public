#!/usr/bin/env python3
"""抜き出した 20 万スポットで、(1) 45S rRNA（BK000964.3）の 31-mer に当たるリードの割合、(2) TruSeq アダプター以降を切った fastq を作る。
使い方: python3 -I pipeline/06c_trim_and_rrna.py <run>"""
import sys
B = 'pipeline/qc/GSE198229_batch'; run = sys.argv[1]; A = 'AGATCGGAAGAGC'
ref = ''.join(l.strip() for l in open(f'{B}/ref/BK000964.fa') if not l.startswith('>')).upper()
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
K = set(ref[i:i + 31] for i in range(len(ref) - 30)) | set(rc(ref)[i:i + 31] for i in range(len(ref) - 30))
f1, f2 = open(f'{B}/sub/{run}_1.fastq'), open(f'{B}/sub/{run}_2.fastq'); o1, o2 = open(f'{B}/trim/{run}_1.fastq', 'w'), open(f'{B}/trim/{run}_2.fastq', 'w')
n = rr = short = trimmed = 0
while True:
    h1 = f1.readline()
    if not h1: break
    s1 = f1.readline().strip(); f1.readline(); q1 = f1.readline().strip(); h2 = f2.readline(); s2 = f2.readline().strip(); f2.readline(); q2 = f2.readline().strip(); n += 1
    if any(s[i:i + 31] in K for s in (s1, s2) for i in (0, 40, 80)): rr += 1
    i1, i2 = s1.find(A), s2.find(A)
    if i1 >= 0 or i2 >= 0: trimmed += 1
    if i1 >= 0: s1, q1 = s1[:i1], q1[:i1]
    if i2 >= 0: s2, q2 = s2[:i2], q2[:i2]
    if len(s1) < 31 or len(s2) < 31: short += 1; continue
    o1.write(f'{h1}{s1}\n+\n{q1}\n'); o2.write(f'{h2}{s2}\n+\n{q2}\n')
print(run, n, '%.2f' % (100 * rr / n), '%.2f' % (100 * trimmed / n), '%.2f' % (100 * short / n), sep='\t')
