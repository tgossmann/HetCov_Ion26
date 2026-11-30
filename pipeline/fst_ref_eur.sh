#!/usr/bin/env bash
# One-off: reference F_ST EurHigh_ref vs EurLow_ref (same method as fst_pair in 01_run_replicate.sh)
set -euo pipefail
source "$(dirname "$0")/config.sh"
O="$WORKDIR/results/EurHigh_ref/rep0"; P="$WORKDIR/results/EurLow_ref/rep0/saf.saf.idx"; N=fst_vs_EurLow_ref
"$REALSFS" "$P" "$O/saf.saf.idx" ${FST_PRIOR_REGION:+-r "$FST_PRIOR_REGION"} -P "$THREADS" > "$O/$N.2dsfs"
"$REALSFS" fst index "$P" "$O/saf.saf.idx" -sfs "$O/$N.2dsfs" -fstout "$O/$N" -P "$THREADS"
"$REALSFS" fst stats "$O/$N.fst.idx" > "$O/$N.global.txt"
"$REALSFS" fst stats2 "$O/$N.fst.idx" -win "$FST_WIN" -step "$FST_STEP_SLIDE" > "$O/$N.sliding.txt"
"$REALSFS" fst stats2 "$O/$N.fst.idx" -win "$FST_WIN" -step "$FST_WIN" > "$O/$N.nonoverlap.txt"
echo "done: $(cat "$O/$N.global.txt")"
