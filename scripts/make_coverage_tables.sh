#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Genome-wide coverage tables for Figures 2 and S1 (P. m. intermedius).
#
# Mean read depth per individual in 50 kb windows with 10 kb steps on all
# assembled chromosomes (RefSeq NC_0317xx) of GCF_001522545.3, at full
# coverage and after downsampling to 10% (2.2x) and 1% (0.22x) of reads.
#
# Depth per window = samtools bedcov sum of per-base depth / window length,
# i.e. averaged over all positions including zero-depth positions.
#
# Usage:
#   bash make_coverage_tables.sh <bam_dir> <reference.fna> <output_dir>
# <bam_dir> contains the full-coverage BAMs (one per individual, indexed),
# named <sample>_*recal_reads.bam. Requires samtools (>= 1.10) and gzip.
# ---------------------------------------------------------------------------
set -euo pipefail

BAMDIR=${1:?"give directory with full-coverage BAMs"}
REF=${2:?"give reference fasta (with .fai)"}
OUT=${3:?"give output directory"}
mkdir -p "$OUT"

IDS="Z0016 Z0017 Z0043 Z0045 Z0046 Z0068 Z0069 Z0070 Z0073 Z0088"
SEED=42

# 50 kb windows, 10 kb steps, chromosomes only
grep -E "^NC_0317" "${REF}.fai" | awk 'BEGIN{OFS="\t"}{for(s=0;s<$2;s+=10000){e=s+50000; if(e>$2)e=$2; print $1,s,e; if(e==$2)break}}' > "$OUT/win.bed"

cov() { samtools bedcov "$OUT/win.bed" "$@" | awk 'BEGIN{OFS="\t"}{L=$3-$2; printf "%s\t%s\t%s",$1,$2,$3; for(i=4;i<=NF;i++) printf "\t%.3f",$i/L; print ""}'; }

FULL=""; DS2=""; DS02=""
for id in $IDS; do
  b=$(ls "$BAMDIR"/${id}_*recal_reads.bam)
  FULL="$FULL $b"
  # downsampled copies (fraction of reads kept: 10% and 1%)
  samtools view -b -s ${SEED}.10 -o "$OUT/${id}_2.2x.bam" "$b" && samtools index "$OUT/${id}_2.2x.bam"
  samtools view -b -s ${SEED}.01 -o "$OUT/${id}_0.22x.bam" "$b" && samtools index "$OUT/${id}_0.22x.bam"
  DS2="$DS2 $OUT/${id}_2.2x.bam"; DS02="$DS02 $OUT/${id}_0.22x.bam"
  echo "$(date) done $id"
done

H="chrom\tstart\tend\t$(echo $IDS | tr ' ' '\t')"
for lev in full 2.2x 0.22x; do
  case $lev in full) B=$FULL;; 2.2x) B=$DS2;; 0.22x) B=$DS02;; esac
  { printf "$H\n"; cov $B; } | gzip > "$OUT/coverage_intermedius_${lev}_50kb.tsv.gz"
done

rm -f "$OUT"/*_2.2x.bam* "$OUT"/*_0.22x.bam* "$OUT/win.bed"
echo "$(date) ALL DONE"
