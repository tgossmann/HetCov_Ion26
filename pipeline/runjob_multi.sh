#!/bin/bash -l
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=47:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --mail-user=sahar.javaheri@tu-dortmund.de
#SBATCH --mail-type=FAIL
#SBATCH --output=/work/msahjava/hetcov_revision/run/slurm/%x_%A_%a.out
# One SLURM array task = one line "EXP_ID FIRST_REP LAST_REP" of the job list ($1):
# runs those replicates one after another with the full pipeline (SFS, theta, FST, PCA, admixture)
H=/work/msahjava/hetcov_revision
export PATH=$H/env/bin:$H/tools/angsd:$H/tools/angsd/misc:$PATH
export LD_LIBRARY_PATH=$H/env/lib:${LD_LIBRARY_PATH:-}
read -r EXP FIRST LAST <<< "$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1")"
st=0
for r in $(seq $FIRST $LAST); do
  echo "$(date) start $EXP rep$r on $(hostname)"
  if bash $H/pipeline/01_run_replicate.sh "$EXP" "$r"; then echo "$(date) OK $EXP rep$r"
  else echo "$(date) FAIL $EXP rep$r (see $H/run/results/$EXP/rep$r/log.txt)"; st=1; fi
done
exit $st
