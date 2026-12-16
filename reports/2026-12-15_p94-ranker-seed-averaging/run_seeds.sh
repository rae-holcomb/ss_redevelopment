#!/bin/zsh
# P94 runs: default model and P91's log-flat variant (B) with 3 seeds, then 5 more default seeds for the noise-floor figure.
# Training only, ~1.5 min per run; finished runs are reused. Waits for other heavy jobs first.
set -e
PY=/opt/anaconda3/envs/ss_openblas/bin/python
ROOT=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/p94_seeds
R=reports/2026-12-15_p94-ranker-seed-averaging
wait_idle() { while ps aux | grep -E "make_romrot|scorecard.py|pytest|run_noise_free|train_ranker_v1.py" | grep -v grep > /dev/null; do sleep 30; done }
wait_idle
nice -n 15 $PY tools/compare_ranker_variants.py --train "base=" "B=--drop-features period --query-weights logflat" --seeds 3 \
    --train-root $ROOT --ref base --ref-target 0.85 --out $R/data/compare
wait_idle
nice -n 15 $PY tools/compare_ranker_variants.py --train "base=" --seeds 8 --train-root $ROOT --ref base --ref-target 0.85 --out $R/data/noise_floor
