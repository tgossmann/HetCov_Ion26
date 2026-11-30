#!/usr/bin/env bash
# Copy chromosome 1 of Adina's 30 BAMs (exact files on de.NBI) + reference genome to LiDO
set -uo pipefail
H="USER@VM_HOST"; P=22; CHR=NC_031768.1   # set address and port of the VM with the full BAMs
D=/work/msahjava/hetcov_revision
REMOTE_REF=/vol/storage/genome/GCF_001522545.3_Parus_major1.1_genomic.fna
[[ -s $D/genome/$(basename $REMOTE_REF).fai ]] || scp -P $P "$H:$REMOTE_REF" "$H:$REMOTE_REF.fai" $D/genome/
ssh -p $P $H 'cat ~/revision_pipeline/bamlists/eurhigh.list ~/revision_pipeline/bamlists/eurlow.list ~/revision_pipeline/bamlists/intermedius.list' > $D/remote_bams.txt
echo "$(wc -l < $D/remote_bams.txt) BAMs to copy"
fetch() {
  r=$1; b=$(basename "$r"); out=$D/bams/$b
  if [[ -s $out.bai ]]; then echo "skip $b"; return; fi
  ssh -p $P $H "samtools view -@ 2 -b -o - '$r' $CHR" > $out.tmp && mv $out.tmp $out && samtools index $out
  want=$(ssh -p $P $H "samtools idxstats '$r'" | awk -v c=$CHR '$1==c{print $3}')
  got=$(samtools idxstats $out | awk -v c=$CHR '$1==c{print $3}')
  if [[ -n "$want" && "$want" == "$got" ]]; then echo "OK   $b $got reads"; else echo "DIFF $b remote=$want local=$got"; rm -f $out.bai; fi
}
export -f fetch; export H P CHR D
xargs -P 3 -I{} bash -c 'fetch "$1"' _ {} < $D/remote_bams.txt
echo "finished: $(grep -c '^OK' $D/fetch.log 2>/dev/null) OK"
