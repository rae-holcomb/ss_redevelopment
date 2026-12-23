#!/bin/zsh
# Rebuild the Roman ranker from nothing: training stars, feature tables, label rule, models, limits, judging. About 20 min on 6 workers.
#   zsh tools/roman_ranker/run_all.sh <ranker name> <noise source in noise.py> <report folder>
# The noise source changes the training light curves only; the training stars and the romrot_v2a test stars stay the same.
set -e
cd "$(dirname "$0")/../.."
export ROMAN_RANKER_NAME=${1:?ranker name} ROMAN_NOISE=${2:?noise source} ROMAN_REPORT=${3:?report folder}
PY=(nice -n 15 $HOME/micromamba/envs/ss_arm64/bin/python)
[[ -f datasets/romrot_ranker_v0.csv ]] || $PY tools/roman_ranker/build.py stars
$PY tools/roman_ranker/build.py tables train
for step in fit choose sizes freeze; do $PY tools/roman_ranker/train.py $step; done
echo "Models and limits are fixed. Commit tools/roman_ranker/frozen*.json before reading on."
$PY tools/roman_ranker/build.py tables dev
$PY tools/roman_ranker/judge.py
