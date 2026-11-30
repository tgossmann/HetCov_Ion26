#!/bin/bash
# submit_lido.sh — submit all references and replicates as SLURM arrays with dependencies
set -euo pipefail
H=/work/msahjava/hetcov_revision; P=$H/pipeline
source $P/config.sh
J=$WORKDIR/joblists; mkdir -p $WORKDIR/slurm $J
: > $J/eurrefs.txt; : > $J/otherrefs.txt; : > $J/intref.txt; : > $J/reps.txt
while IFS=$'\t' read -r exp panel lab ds fixed ref fst pca; do
  [[ $exp == exp_id ]] && continue
  allone=1; IFS=',' read -ra parts <<< "$ds"
  for p in "${parts[@]}"; do [[ ${p#*:} == 1 ]] || allone=0; done
  if [[ $allone == 1 ]]; then
    case $exp in
      EurHigh_ref|EurLow_ref) echo "$exp 0" >> $J/eurrefs.txt ;;
      Int_ref)                echo "$exp 0" >> $J/intref.txt ;;
      *)                      echo "$exp 0" >> $J/otherrefs.txt ;;
    esac
  else for r in $(seq 1 $NREP); do echo "$exp $r" >> $J/reps.txt; done; fi
done < $DESIGN
n() { wc -l < "$1"; }
A=$(sbatch --parsable -J eurref --array=1-$(n $J/eurrefs.txt) $P/runjob.sh $J/eurrefs.txt)
B=$(sbatch --parsable -J ref    --array=1-$(n $J/otherrefs.txt) $P/runjob.sh $J/otherrefs.txt)
C=$(sbatch --parsable -J intref --dependency=afterok:$A --array=1-1 $P/runjob.sh $J/intref.txt)
D=$(sbatch --parsable -J rep    --dependency=afterok:$A --array=1-$(n $J/reps.txt)%${MAXPAR:-200} $P/runjob.sh $J/reps.txt)
echo "eurref=$A ($(n $J/eurrefs.txt))  ref=$B ($(n $J/otherrefs.txt))  intref=$C (1)  rep=$D ($(n $J/reps.txt), max ${MAXPAR:-200} at once)"
