#!/usr/bin/env bash
# 01_run_replicate.sh EXP_ID REP  — downsample -> depth -> SAF -> SFS -> thetas -> FST -> PCA
set -euo pipefail
source "$(dirname "$0")/config.sh"

EXP=${1:?usage: 01_run_replicate.sh EXP_ID REP}
REP=${2:?usage: 01_run_replicate.sh EXP_ID REP}

line=$(awk -F'\t' -v e="$EXP" 'NR>1 && $1==e' "$DESIGN")
[[ -n "$line" ]] || { echo "ERROR: $EXP not in $DESIGN" >&2; exit 1; }
IFS=$'\t' read -r _ PANEL COVLAB DS FIXED REFEXP FSTSPEC PCASPEC <<< "$line"

OUT="$WORKDIR/results/$EXP/rep$REP"
[[ -f "$OUT/DONE" ]] && { echo "[$EXP rep$REP] already done" >&2; exit 0; }
rm -rf "$OUT"; mkdir -p "$OUT/tmp"
exec 2> "$OUT/log.txt"
set -x

isref=1
IFS=',' read -ra DSPARTS <<< "$DS"
for p in "${DSPARTS[@]}"; do [[ "${p#*:}" == "1" ]] || isref=0; done
if [[ $isref == 1 && $REP != 0 ]]; then echo "reference rows only need REP 0" >&2; exit 1; fi
if [[ $isref == 0 && $REP == 0 ]]; then echo "downsampled rows need REP >= 1" >&2; exit 1; fi

depth_of() { "$SAMTOOLS" coverage -H -r "$REGION" "$1" | awk '{print $7}'; }
ref_depth() { awk -F'\t' -v s="$1" '$1==s{print $2}' "$WORKDIR/region_depth.tsv"; }
SAMPLES="$OUT/samples.tsv"
echo -e "sample\tlist\trole\tfraction\tmeandepth\tbam" > "$SAMPLES"
declare -A have=()
for p in "${DSPARTS[@]}"; do
  l=${p%%:*}; f=${p#*:}
  while read -r rb; do
    s=$(basename "$rb" .bam)
    [[ -n "${have[$s]:-}" ]] && continue; have[$s]=1
    if [[ "$f" == "1" ]]; then
      bam="$rb"; d=$(ref_depth "$s")
    else
      bam="$OUT/tmp/$s.bam"
      "$SAMTOOLS" view -@ "$THREADS" -b -s "${REP}.${f#0.}" -o "$bam" "$rb" "$REGION"
      "$SAMTOOLS" index "$bam"
      d=$(depth_of "$bam")
    fi
    echo -e "$s\t$l\tdownsampled\t$f\t$d\t$bam" >> "$SAMPLES"
  done < "$WORKDIR/lists/$l.list"
done
if [[ "$FIXED" != "-" ]]; then
  for l in ${FIXED//+/ }; do
    while read -r rb; do
      s=$(basename "$rb" .bam)
      [[ -n "${have[$s]:-}" ]] && continue; have[$s]=1
      echo -e "$s\t$l\tfixed\t1\t$(ref_depth "$s")\t$rb" >> "$SAMPLES"
    done < "$WORKDIR/lists/$l.list"
  done
fi
awk -F'\t' 'NR>1{print $6}' "$SAMPLES" > "$OUT/saf.bamlist"
run_saf() {
  "$ANGSD" -b "$1" -r "$REGION" -anc "$REF" -ref "$REF" -GL 2 -doSaf 1 \
           -P "$THREADS" $FILTERS -out "$2"
}
run_saf "$OUT/saf.bamlist" "$OUT/saf"
"$REALSFS" "$OUT/saf.saf.idx" -fold 1 -P "$THREADS" > "$OUT/sfs_folded.sfs"
"$REALSFS" saf2theta "$OUT/saf.saf.idx" -sfs "$OUT/sfs_folded.sfs" \
           -outname "$OUT/theta" $SAF2THETA_FOLD -P "$THREADS"
"$THETASTAT" do_stat "$OUT/theta.thetas.idx" -outnames "$OUT/theta_chr"
"$THETASTAT" do_stat "$OUT/theta.thetas.idx" -win "$THETA_WIN" -step "$THETA_WIN" -outnames "$OUT/theta_nonoverlap"
"$THETASTAT" do_stat "$OUT/theta.thetas.idx" -win "$THETA_WIN" -step "$THETA_STEP_SLIDE" -outnames "$OUT/theta_sliding"

fst_pair() {
  "$REALSFS" "$1" "$2" ${FST_PRIOR_REGION:+-r "$FST_PRIOR_REGION"} -P "$THREADS" > "$OUT/$3.2dsfs"
  "$REALSFS" fst index "$1" "$2" -sfs "$OUT/$3.2dsfs" -fstout "$OUT/$3" -P "$THREADS"
  "$REALSFS" fst stats "$OUT/$3.fst.idx" > "$OUT/$3.global.txt"
  "$REALSFS" fst stats2 "$OUT/$3.fst.idx" -win "$FST_WIN" -step "$FST_STEP_SLIDE" > "$OUT/$3.sliding.txt"
  "$REALSFS" fst stats2 "$OUT/$3.fst.idx" -win "$FST_WIN" -step "$FST_WIN" > "$OUT/$3.nonoverlap.txt"
}
if [[ "$FSTSPEC" != "-" ]]; then
  IFS=';' read -ra specs <<< "$FSTSPEC"
  for sp in "${specs[@]}"; do
    case "$sp" in
      vs:*)
        P=${sp#vs:}
        pidx="$WORKDIR/results/$P/rep0/saf.saf.idx"
        [[ -s "$pidx" ]] || { echo "ERROR: partner $P not finished (run reference rows first)" >&2; exit 1; }
        fst_pair "$pidx" "$OUT/saf.saf.idx" "fst_vs_$P" ;;
      split:*:*)
        IFS=':' read -r _ A B <<< "$sp"
        for g in "$A" "$B"; do
          xargs -n1 basename < "$WORKDIR/lists/$g.list" | sed 's/\.bam$//' > "$OUT/tmp/$g.ids"
          awk -F'\t' 'NR==FNR{k[$1]; next} FNR>1 && ($1 in k){print $6}' "$OUT/tmp/$g.ids" "$SAMPLES" > "$OUT/split_$g.bamlist"
          [[ -s "$OUT/split_$g.bamlist" ]] || { echo "ERROR: no samples of $g in $EXP" >&2; exit 1; }
          run_saf "$OUT/split_$g.bamlist" "$OUT/split_$g"
        done
        fst_pair "$OUT/split_$A.saf.idx" "$OUT/split_$B.saf.idx" "fst_split_${A}_${B}" ;;
    esac
  done
fi
if [[ "$PCASPEC" != "-" ]]; then
  IFS=';' read -ra specs <<< "$PCASPEC"
  for sp in "${specs[@]}"; do
    name="pca_${sp//+/_}"
    cp "$SAMPLES" "$OUT/$name.samples.tsv"
    if [[ "$sp" != "self" ]]; then
      for l in ${sp//+/ }; do
        while read -r rb; do
          s=$(basename "$rb" .bam)
          grep -q -P "^$s\t" "$OUT/$name.samples.tsv" && continue
          echo -e "$s\t$l\tadded\t1\t$(ref_depth "$s")\t$rb" >> "$OUT/$name.samples.tsv"
        done < "$WORKDIR/lists/$l.list"
      done
    fi
    awk -F'\t' 'NR>1{print $6}' "$OUT/$name.samples.tsv" > "$OUT/$name.bamlist"
    "$ANGSD" -b "$OUT/$name.bamlist" -r "$REGION" -ref "$REF" -GL 2 -doGlf 2 \
             -doMajorMinor 1 -doMaf 1 -SNP_pval "$SNP_PVAL" -P "$THREADS" $FILTERS -out "$OUT/$name"
    pe=""; [[ "$sp" == self && ( "$PANEL" == Intermedius || "$PANEL" == WithinMix ) ]] && pe="-e 1"
    "$PCANGSD" --beagle "$OUT/$name.beagle.gz" --out "$OUT/$name" -t "$THREADS" > "$OUT/$name.pcangsd.txt" 2>&1
    [[ -s "$OUT/$name.cov" ]] || { echo "ERROR: pcangsd produced no $name.cov" >&2; exit 1; }
    if [[ -n "${NGSADMIX:-}" ]]; then
      bests=""; bestl=""
      for sd in $(seq 1 "${ADMIX_SEEDS:-3}"); do
        "$NGSADMIX" -likes "$OUT/$name.beagle.gz" -K "${ADMIX_K:-2}" -seed "$sd" -P "$THREADS" -o "$OUT/tmp/${name}_admix_s$sd"
        l=$(grep -o 'best like=[-0-9.e+]*' "$OUT/tmp/${name}_admix_s$sd.log" | tail -1 | cut -d= -f2)
        if [[ -z "$bestl" ]] || awk -v a="$l" -v b="$bestl" 'BEGIN{exit !(a>b)}'; then bests=$sd; bestl=$l; fi
      done
      cp "$OUT/tmp/${name}_admix_s$bests.qopt" "$OUT/$name.admix.qopt"
      echo "$bestl" > "$OUT/$name.admix.like"
    fi
  done
fi
if [[ $REP != 0 ]]; then
  [[ $KEEP_BAMS == 1 ]] || rm -rf "$OUT/tmp"
  if [[ $KEEP_SAF != 1 ]]; then
    rm -f "$OUT"/*.saf.gz "$OUT"/*.saf.pos.gz "$OUT"/*.saf.idx \
          "$OUT"/*.thetas.gz "$OUT"/*.thetas.idx "$OUT"/*.fst.gz "$OUT"/*.fst.idx \
          "$OUT"/*.beagle.gz "$OUT"/*.mafs.gz
  fi
else
  rm -rf "$OUT/tmp"
fi
date > "$OUT/DONE"
