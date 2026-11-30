#!/usr/bin/env bash
# 02_run_all.sh [EXP_ID ...] — references first (those needing other references after them), then replicates
set -uo pipefail
source "$(dirname "$0")/config.sh"
RUN="$PIPE_DIR/01_run_replicate.sh"
mkdir -p "$WORKDIR/logs"

declare -A want=(); for e in "$@"; do want[$e]=1; done
refs=(); refs2=(); reps=()
while IFS=$'\t' read -r exp panel lab ds fixed ref fst pca; do
  [[ "$exp" == "exp_id" ]] && continue
  [[ $# -gt 0 && -z "${want[$exp]:-}" ]] && continue
  allone=1
  IFS=',' read -ra parts <<< "$ds"
  for p in "${parts[@]}"; do [[ "${p#*:}" == "1" ]] || allone=0; done
  if [[ $allone == 1 && "$fst" == *vs:* ]]; then refs2+=("$exp 0")
  elif [[ $allone == 1 ]]; then refs+=("$exp 0")
  else for r in $(seq 1 "$NREP"); do reps+=("$exp $r"); done; fi
done < "$DESIGN"

run_batch() {
  xargs -P "$JOBS" -L 1 bash -c '
    if bash "$0" "$1" "$2"; then echo "OK    $1 rep$2"
    else echo "FAIL  $1 rep$2  (see '"$WORKDIR"'/results/$1/rep$2/log.txt)"; fi' "$RUN" \
  | tee -a "$WORKDIR/logs/run_$(date +%Y%m%d).log"
}
echo "== phase 1: ${#refs[@]} reference jobs" >&2
[[ ${#refs[@]} -gt 0 ]] && printf '%s\n' "${refs[@]}" | run_batch
echo "== phase 1b: ${#refs2[@]} reference jobs that need the phase-1 references" >&2
[[ ${#refs2[@]} -gt 0 ]] && printf '%s\n' "${refs2[@]}" | run_batch
echo "== phase 2: ${#reps[@]} replicate jobs" >&2
[[ ${#reps[@]} -gt 0 ]] && printf '%s\n' "${reps[@]}" | run_batch
nfail=$(grep -c '^FAIL' "$WORKDIR/logs/run_$(date +%Y%m%d).log" 2>/dev/null || true)
echo "== finished; FAIL lines in today's log: ${nfail:-0}" >&2
