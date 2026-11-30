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
# One SLURM array task = one line "EXP_ID REP" of the job list given as $1
H=/work/msahjava/hetcov_revision
export PATH=$H/env/bin:$H/tools/angsd:$H/tools/angsd/misc:$PATH
export LD_LIBRARY_PATH=$H/env/lib:${LD_LIBRARY_PATH:-}
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1")
set -- $L
echo "$(date) start $1 rep$2 on $(hostname)"
if bash $H/pipeline/01_run_replicate.sh "$1" "$2"; then echo "$(date) OK $1 rep$2"
else echo "$(date) FAIL $1 rep$2 (see $H/run/results/$1/rep$2/log.txt)"; exit 1; fi
