PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKDIR="/work/msahjava/hetcov_revision/run"
REF="/work/msahjava/hetcov_revision/genome/GCF_001522545.3_Parus_major1.1_genomic.fna"
BAMLIST_DIR="$PIPE_DIR/bamlists"
DESIGN="$PIPE_DIR/design.tsv"
REGION="NC_031768.1"
NREP=100
THREADS=4
JOBS=3
# Recommended for the revision (decide with Toni):
#   FILTERS="-uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 -minMapQ 20 -minQ 20 -C 50 -baq 1"
FILTERS=""
SNP_PVAL="1e-6"
SAF2THETA_FOLD="-fold 1"
THETA_WIN=50000;  THETA_STEP_SLIDE=10000
FST_WIN=50000;    FST_STEP_SLIDE=10000
KEEP_BAMS=0
KEEP_SAF=0
SAMTOOLS=/work/msahjava/hetcov_revision/env/bin/samtools
ANGSD=/work/msahjava/hetcov_revision/tools/angsd/angsd
REALSFS=/work/msahjava/hetcov_revision/tools/angsd/misc/realSFS
THETASTAT=/work/msahjava/hetcov_revision/tools/angsd/misc/thetaStat
PCANGSD=/work/msahjava/hetcov_revision/env/bin/pcangsd
NGSADMIX=/work/msahjava/hetcov_revision/tools/angsd/misc/NGSadmix
ADMIX_K=2
ADMIX_SEEDS=3
FST_PRIOR_REGION=""
