#!/bin/bash
# 新設計の実行を順に流す: (1) 区間の確認が済むのを待つ → (2) 階層ベイズ（同じ 40 条件、100 反復）→ (3) グループ数 → (4) ヒトの効果の下限
cd "$(dirname "$0")/.."; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
until grep -q "40/40 conditions" sim/results/loo_intervals.log; do sleep 30; done
for x in bayes groups human; do env/venv/bin/python sim/loo_sim.py sim/config_loo_$x.yaml sim/results/loo_$x 12 > sim/results/loo_$x.log 2>&1; grep conditions sim/results/loo_$x.log | tail -1; done
