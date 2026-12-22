#!/bin/zsh
# Copy of runs/v10/score4.sh: run it from there (it writes next to itself).
# score4.sh <tag> <git-ref>: freeze <git-ref> under runs/v10/src_<tag>, then run the four judging runs + synth200 on it
set -u
W=$(cd "$(dirname $0)/../.." && pwd); P=/Users/raeholcomb/micromamba/envs/ss_arm64/bin/python
N="/Users/raeholcomb/Library/Application Support/Claude/side-session-notes/local_f4cd8c76-0431-4ff2-b99a-55dc024be625"
S=$W/runs/v10/src_$1; rm -rf $S; mkdir -p $S; git -C $W archive $2 -- benchmarks claude_files datasets tools | tar -x -C $S
git -C $W rev-parse $2 > $S/COMMIT; mkdir -p $S/data; ln -s /Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/smarts_dev $S/data/smarts_dev
cd $S
echo "v10 scorecards ($1) running, 6 workers, since $(date)" > "$N/v10_heavy_job.txt"
for s in a:dev_medium_clean_v2 b:dev_medium_b_clean; do for m in fy as; do
 extra=(); [ $m = fy ] && extra=(--ignore-manifest-sectors)
 o=$W/runs/v10/$1_${s%%:*}_$m
 nice -n 15 $P benchmarks/scorecard.py --manifest datasets/${s#*:}.csv --data-root data/smarts_dev $extra --n-workers 6 --outdir $o > $o.log 2>&1 || echo FAIL $s $m
 tail -2 $o.log | head -1
done; done
nice -n 15 $P benchmarks/scorecard.py --synthetic 200 --n-workers 6 --outdir $W/runs/v10/$1_synth > $W/runs/v10/$1_synth.log 2>&1 || echo FAIL synth
tail -2 $W/runs/v10/$1_synth.log | head -1
echo "v10 scorecards ($1) finished $(date)" > "$N/v10_heavy_job.txt"
date
