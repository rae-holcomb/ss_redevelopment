#!/bin/zsh
# stage_v10.sh <destination>: copy the proposed _v10 runs (runs/v10/c2_*) under their baseline names.
# Default destination is runs/v10/proposed. Pass benchmarks/baselines only after Rae has approved the refresh.
set -eu
cd "$(dirname $0)/../.."
D=${1:-runs/v10/proposed}; mkdir -p $D
for p in a_fy:dev_medium_clean_v2_fullyear a_as:dev_medium_clean_v2_assigned b_fy:dev_medium_b_clean_fullyear b_as:dev_medium_b_clean_assigned synth:synth200_s0; do
  s=runs/v10/c2_${p%%:*}; n=$D/${p#*:}_v10
  cp $s/metrics.json $n.json; mkdir -p ${n}_tables; cp $s/per_star.csv $s/per_method.csv ${n}_tables/
done
ls $D
