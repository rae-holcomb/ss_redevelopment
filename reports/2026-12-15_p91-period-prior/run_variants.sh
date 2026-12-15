#!/bin/zsh
# P91 training runs (training only; no pipeline). Waits for other heavy jobs before each run.
cd /Users/raeholcomb/Documents/GitHub/ss_redevelopment/.claude/worktrees/t22-t23-scorecard-v4-f5b694
R=/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/p81p91
PY=/opt/anaconda3/envs/ss_openblas/bin/python
NOP=period,log_period,fitted_P,tess_timescale_rel_dist
STRICT=$NOP,period_frac_of_baseline,P_over_lc_baseline,n_cycles_spanned,n_teeth_available,P_over_longest_segment,n_cycles_observed_total,P_over_reach,n_peaks_required,few_peaks,gate_n_peaks_threshold
run() { name=$1; shift
  while ps aux | grep -E "make_romrot|scorecard.py|pytest|run_noise_free" | grep -v grep > /dev/null; do sleep 60; done
  [ -f $R/$name/summary.csv ] && return
  nice -n 15 $PY tools/train_ranker_v1.py --outdir $R/$name "$@" > $R/$name.log 2>&1; echo "$name $?"; }
run p91_A --drop-features period
run p91_B --drop-features period --query-weights logflat
run p91_C --drop-features $NOP
run p91_B_cad --drop-features period --query-weights logflat --add-p-over-cadence
run p91_C_strict --drop-features $STRICT
run p91_B_tiltm1 --drop-features period --query-weights logflat --weight-tilt -1
run p91_B_tiltp1 --drop-features period --query-weights logflat --weight-tilt 1
run p91_C_tiltm1 --drop-features $NOP --query-weights logflat --weight-tilt -1
run p91_C_tiltp1 --drop-features $NOP --query-weights logflat --weight-tilt 1
run p91_A_s1 --drop-features period --seed 1
run p91_B_s1 --drop-features period --query-weights logflat --seed 1
run base_s1 --seed 1
echo all done
