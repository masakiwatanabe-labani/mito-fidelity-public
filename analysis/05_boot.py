#!/usr/bin/env python3
"""Phase 3: 全部の対比（主と変形）で、個体の再標本化 1,000 回の効果を作って置く（analysis/effects/<tag>/boot.npy。git には入れない）。
使い方: OMP_NUM_THREADS=2 env/venv/bin/python analysis/05_boot.py"""
import os, sys, time; sys.path.insert(0, 'analysis'); import lib_components as L
from multiprocessing import Pool
def f(t): t0 = time.time(); b = L.DS(t).boot(); return t, b.shape, round(time.time() - t0)
if __name__ == '__main__':
    tags = sorted(os.listdir(L.EFF))
    with Pool(6) as p:
        for r in p.imap_unordered(f, tags): print(*r, flush=True)
