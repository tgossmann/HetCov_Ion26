#!/bin/bash -l
#SBATCH --job-name=supp_chr1
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=47:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --mail-user=sahar.javaheri@tu-dortmund.de
#SBATCH --mail-type=END,FAIL
#SBATCH --output=/work/msahjava/hetcov_revision/run/slurm/%x_%j.out
# ---------------------------------------------------------------------------
# 32_supp_chr1.sh - chromosome 1 single runs for the supplementary figures that
# were originally genome-wide (S4-S8, S11, S12). Same ANGSD settings as the
# replicate pipeline (see pipeline/01_run_replicate.sh). Downsampled data use
# seed 1, i.e. they are identical to replicate 1 of the pipeline.
#
#   S4, S6  PCA of all 30 birds at full coverage   -> existing Int_ref/rep0 .cov
#   S5      intermedius downsampled                -> existing Int_*/rep1 .cov
#   S7      pairwise PCA (intermedius + one European dataset, full coverage)
#   S8      asymmetric downsampling (one population at 1%, the other full)
#   S11     Evanno, full coverage (NGSadmix K=1..6 x 10 runs)
#   S12     Evanno, intermedius at 10%, 5%, 1% (European individuals full)
#
# Run from /work/msahjava/hetcov_revision:  sbatch 32_supp_chr1.sh
# ---------------------------------------------------------------------------
set -euo pipefail
B=/work/msahjava/hetcov_revision
export PATH=$B/env/bin:$B/tools/angsd:$B/tools/angsd/misc:$PATH
export LD_LIBRARY_PATH=$B/env/lib:${LD_LIBRARY_PATH:-}
cd "$B"
source pipeline/config.sh            # REF REGION SAMTOOLS ANGSD PCANGSD NGSADMIX SNP_PVAL
O=$B/run/supp_chr1; mkdir -p "$O/admix"
T=${SLURM_CPUS_PER_TASK:-8}
L=$B/pipeline/bamlists
R=$B/run/results
log() { echo "$(date '+%F %T')  $*"; }

# downsample every BAM of a list:  ds <list> <fraction> <outdir>   (seed 1)
ds() {
  mkdir -p "$3"
  while read -r b; do
    [[ -z "$b" ]] && continue
    o="$3/$(basename "$b")"
    [[ -s "$o" ]] || { "$SAMTOOLS" view -@ 2 -b -s "1.${2#0.}" -o "$o" "$b" && "$SAMTOOLS" index "$o"; }
  done < "$1"
}

# genotype likelihoods + PCA:  gl <name> <bamlist>
gl() {
  if [[ ! -s "$O/$1.cov" ]]; then
    log "ANGSD $1"
    "$ANGSD" -b "$2" -r "$REGION" -ref "$REF" -GL 2 -doGlf 2 -doMajorMinor 1 -doMaf 1 \
      -SNP_pval "$SNP_PVAL" -P "$T" -out "$O/$1" > "$O/$1.angsd.log" 2>&1
    "$PCANGSD" --beagle "$O/$1.beagle.gz" --out "$O/$1" -t "$T" > "$O/$1.pcangsd.txt" 2>&1
  fi
}

# NGSadmix K=1..6 x 10 seeds:  admix <name> <beagle>
admix() {
  log "NGSadmix $1"
  for K in 1 2 3 4 5 6; do for s in $(seq 1 10); do
    f="$O/admix/${1}_K${K}_s${s}"
    [[ -s "$f.log" ]] || echo "$NGSADMIX -likes $2 -K $K -seed $s -P 2 -o $f > /dev/null 2>&1"
  done; done | xargs -P $((T / 2)) -I{} bash -c "{}"
}

# --- S11: Evanno at full coverage (existing 30-bird beagle) -----------------
admix full30 "$R/Int_ref/rep0/pca_eurhigh_eurlow.beagle.gz"

# --- S12 (+ S5 check): intermedius at 10%, 5%, 1% with Europeans full -----
for x in 2.2x:0.1 1.1x:0.05 0.22x:0.01; do
  lev=${x%%:*}; frac=${x##*:}
  ds "$L/intermedius.list" "$frac" "$O/ds_Int_$lev"
  sed "s#$R/Int_$lev/rep1/tmp/#$O/ds_Int_$lev/#" "$R/Int_$lev/rep1/pca_eurhigh_eurlow.bamlist" > "$O/Int_${lev}_30.bamlist"
  gl "Int_${lev}_30" "$O/Int_${lev}_30.bamlist"
  admix "Int_${lev}_30" "$O/Int_${lev}_30.beagle.gz"
done

# --- S7: pairwise PCA at full coverage -------------------------------------
cat "$L/eurhigh.list" "$L/intermedius.list" > "$O/pair_EurHigh.bamlist"
cat "$L/eurlow.list"  "$L/intermedius.list" > "$O/pair_EurLow.bamlist"
gl pair_EurHigh "$O/pair_EurHigh.bamlist"
gl pair_EurLow  "$O/pair_EurLow.bamlist"

# --- S8: asymmetric downsampling (one population at 1%) ---------------------
ds "$L/eurhigh.list" 0.01 "$O/ds_EurHigh_0.55x"
{ ls "$O"/ds_EurHigh_0.55x/*.bam; cat "$L/intermedius.list"; } > "$O/asym_EurHigh0.55x.bamlist"
{ cat "$L/eurhigh.list"; ls "$O"/ds_Int_0.22x/*.bam; } > "$O/asym_Int0.22x.bamlist"
gl asym_EurHigh0.55x "$O/asym_EurHigh0.55x.bamlist"
gl asym_Int0.22x     "$O/asym_Int0.22x.bamlist"

log "ALL DONE"
