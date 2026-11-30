#!/usr/bin/env bash
# 00_prepare.sh — checks BAMs (read in place, never copied), records depth over REGION, checks design.tsv
set -euo pipefail
source "$(dirname "$0")/config.sh"

mkdir -p "$WORKDIR"/{lists,results,logs}
DEPTH_TSV="$WORKDIR/region_depth.tsv"

need() { command -v "$1" >/dev/null 2>&1 || { echo "ERROR: '$1' not found on PATH" >&2; exit 1; }; }
need "$SAMTOOLS"; need "$ANGSD"; need "$REALSFS"; need "$THETASTAT"
command -v "$PCANGSD" >/dev/null 2>&1 || echo "WARNING: pcangsd not found; PCA steps will fail" >&2
[[ -s "$REF" ]] || { echo "ERROR: reference $REF not found" >&2; exit 1; }
[[ -s "$REF.fai" ]] || { echo "ERROR: $REF.fai missing" >&2; exit 1; }

declare -A seen=()
echo -e "sample\tmeandepth" > "$DEPTH_TSV"
for lst in "$BAMLIST_DIR"/*.list; do
  name=$(basename "$lst" .list)
  out_list="$WORKDIR/lists/$name.list"; : > "$out_list"
  while read -r bam; do
    [[ -z "$bam" || "$bam" == \#* ]] && continue
    [[ -s "$bam" ]] || { echo "ERROR: $bam (in $name.list) not found" >&2; exit 1; }
    [[ -s "$bam.bai" || -s "${bam%.bam}.bai" || -s "$bam.csi" ]] || { echo "ERROR: $bam has no index (.bai)" >&2; exit 1; }
    s=$(basename "$bam" .bam)
    if [[ -z "${seen[$s]:-}" ]]; then
      d=$("$SAMTOOLS" coverage -H -r "$REGION" "$bam" | awk '{print $7}')
      echo -e "$s\t$d" >> "$DEPTH_TSV"
      echo "[prepare] $s  depth over $REGION: $d" >&2
      seen[$s]=1
    fi
    echo "$bam" >> "$out_list"
  done < "$lst"
done

bad=0
declare -A exps=() isref=()
while IFS=$'\t' read -r exp panel lab ds fixed ref fst pca; do
  [[ "$exp" == "exp_id" ]] && continue
  exps[$exp]=1; allone=1
  IFS=',' read -ra parts <<< "$ds"
  for p in "${parts[@]}"; do
    l=${p%%:*}; f=${p#*:}
    [[ -s "$WORKDIR/lists/$l.list" ]] || { echo "DESIGN ERROR ($exp): list '$l' not in bamlists/" >&2; bad=1; }
    awk -v f="$f" 'BEGIN{exit !(f>0 && f<=1)}' || { echo "DESIGN ERROR ($exp): fraction '$f' not in (0,1]" >&2; bad=1; }
    [[ "$f" == "1" ]] || { allone=0; [[ "$f" == 0.* ]] || { echo "DESIGN ERROR ($exp): write fractions as 0.xx" >&2; bad=1; }; }
  done
  [[ $allone == 1 ]] && isref[$exp]=1
  for l in ${fixed//+/ } ${pca//[;+]/ }; do
    [[ "$l" == "-" || "$l" == "self" ]] && continue
    l=${l//,/ }
    for x in $l; do [[ -s "$WORKDIR/lists/$x.list" ]] || { echo "DESIGN ERROR ($exp): list '$x' not in bamlists/" >&2; bad=1; }; done
  done
done < "$DESIGN"
while IFS=$'\t' read -r exp panel lab ds fixed ref fst pca; do
  [[ "$exp" == "exp_id" ]] && continue
  [[ "$ref" == "-" || -n "${exps[$ref]:-}" ]] || { echo "DESIGN ERROR ($exp): ref_exp '$ref' not defined" >&2; bad=1; }
  IFS=';' read -ra specs <<< "$fst"
  for sp in "${specs[@]}"; do
    case "$sp" in
      -) ;;
      vs:*) p=${sp#vs:}; [[ -n "${isref[$p]:-}" ]] || { echo "DESIGN ERROR ($exp): FST partner '$p' must be a reference row" >&2; bad=1; } ;;
      split:*:*) IFS=':' read -r _ a b <<< "$sp"
                 for x in "$a" "$b"; do [[ -s "$WORKDIR/lists/$x.list" ]] || { echo "DESIGN ERROR ($exp): list '$x' not found" >&2; bad=1; }; done ;;
      *) echo "DESIGN ERROR ($exp): unknown fst spec '$sp'" >&2; bad=1 ;;
    esac
  done
done < "$DESIGN"
[[ $bad == 0 ]] && echo "[prepare] design.tsv OK" >&2 || { echo "[prepare] fix design.tsv first" >&2; exit 1; }
