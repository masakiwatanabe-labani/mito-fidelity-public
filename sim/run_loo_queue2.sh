#!/bin/bash
# run_loo_queue.sh のあとに、誤差分散の作り方を変えた版（vc_mode: scaled）を同じ 40 条件で流す
cd "$(dirname "$0")/.."; export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
until [ -s sim/results/loo_human.timing.json ]; do sleep 30; done
env/venv/bin/python sim/loo_sim.py sim/config_loo_scaled.yaml sim/results/loo_scaled 12 > sim/results/loo_scaled.log 2>&1; grep conditions sim/results/loo_scaled.log | tail -1
