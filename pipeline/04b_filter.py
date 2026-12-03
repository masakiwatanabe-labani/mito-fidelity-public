#!/usr/bin/env python3
"""標準入力（FASTQ）から、アンカー配列のどれかを含む行だけを標準出力に出す。使い方: ... | python3 -I 04b_filter.py anchors.grep"""
import sys
A = [l.strip().encode() for l in open(sys.argv[1]) if l.strip()]
inp, out, rest = sys.stdin.buffer, sys.stdout.buffer, b''
while True:
    buf = inp.read(1 << 24)
    if not buf: break
    buf = rest + buf; cut = buf.rfind(b'\n') + 1; rest = buf[cut:]; buf = buf[:cut]; seen = set()
    for a in A:
        i = buf.find(a)
        while i >= 0:
            s = buf.rfind(b'\n', 0, i) + 1; e = buf.find(b'\n', i)
            if s not in seen: seen.add(s); out.write(buf[s:e + 1])
            i = buf.find(a, e)
