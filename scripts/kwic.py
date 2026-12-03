#!/usr/bin/env python3
"""使い方: kwic.py label 'regex' [before] [after] [max]  — meta/epmc/<label>.txt から前後つきで抜き出す"""
import sys, re
label, pat = sys.argv[1], sys.argv[2]
b, a, m = (int(x) for x in (sys.argv[3:6] + ['200', '400', '4'][len(sys.argv) - 3:]))
t = re.sub(r'\s+', ' ', open(f'meta/epmc/{label}.txt').read())
print(f'=== {label} :: {pat}'); last = -1; n = 0
for mo in re.finditer(pat, t, re.I):
    if mo.start() < last: continue
    print('  …' + t[max(0, mo.start() - b): mo.end() + a] + '…'); last = mo.end() + a; n += 1
    if n >= m: break
if n == 0: print('  (no match)')
