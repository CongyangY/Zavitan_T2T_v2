#!/bin/bash
set -euo pipefail
export LC_ALL=C
base=/srv/zavitan/work
gap=$base/04_gapclose
a=$gap/accel
export PATH=$base/00_env/t2t_tools/bin:$a/bin:$PATH
cd "$a/$1"
exec 8>>merge.lock
flock 8
export TMPDIR=$PWD
[[ ! -f bam.done ]] || exit 0
workers=(a{1,2} b{1..5})
bams=()
if [[ $1 == round1 ]]; then
  workers=(../prefix "${workers[@]}")
else
  workers=(a{1..4} b{1..5})
fi
printf 'shard\traw\tblocked\tprimary\tretained_bp\n' >read_audit.tsv
for w in "${workers[@]}"; do
  until [[ -f $w/done ]]; do sleep 45; done
  if [[ $w != ../prefix ]]; then bams+=("$w/sorted.bam"); fi
  printf '%s\t' "$w" >>read_audit.tsv
  cat "$w/counts" >>read_audit.tsv
done
# The rescued sort runs lack @HD. Let a completed coordinate sort provide it.
if [[ $1 == round1 ]]; then bams+=(../prefix/part.000{0,1,2}.keep); fi
cat "${workers[@]/%//order}" | sort >assigned.keys
cmp "$a/all.keys" assigned.keys
awk 'NR>1{for(i=2;i<=5;i++)s[i]+=$i}END{printf "%.0f\t%.0f\t%.0f\t%.0f\n",s[2],s[3],s[4],s[5]}' read_audit.tsv >total.tsv
cmp "$base/01_data/hifi_all_adapter_metrics.tsv" total.tsv
printf 'total\t' >>read_audit.tsv
cat total.tsv >>read_audit.tsv
awk '{print "@SQ\tSN:"$1"\tLN:"$2}' ref.fa.fai >expected.sq
for bam in "${bams[@]}"; do
  samtools quickcheck "$bam"
  samtools view -H "$bam" | grep '^@SQ' >actual.sq
  cmp expected.sq actual.sq
done
sort -S 12G --parallel=8 "${workers[@]/%//emitted.tsv}" >expected.records
# Every QNAME must have exactly one primary, including unmapped reads.
awk -F'\t' 'function flush(){if(last!="" && n!=1){print last,n >"/dev/stderr"; exit 1}}
  $1!=last {flush();last=$1;n=0} int($2/256)%2==0 && int($2/2048)%2==0{n++} END{flush()}' expected.records
if [[ $1 == round2 ]]; then
  # Same clean molecules as round one. Flags, split counts and locations may differ.
  cmp <(cut -f1 ../round1/expected.records | uniq) <(cut -f1 expected.records | uniq)
fi
date
samtools merge -f -@ 32 -l 3 --write-index -o merged.tmp.bam "${bams[@]}"
samtools quickcheck merged.tmp.bam
hifi_ids merged.tmp.bam merged.records >observed.tsv
test -s merged.tmp.bam.csi
sort -S 12G --parallel=8 merged.records >observed.sorted
cmp expected.records observed.sorted
[[ $(cut -f2 observed.tsv) == $(cut -f3 total.tsv) ]]
printf 'file\tprimary\tsecondary\tsupplementary\tunmapped\n' >alignment_audit.tsv
sed 's/^merged.tmp.bam/hifi.gapfilled.bam/' observed.tsv >>alignment_audit.tsv
cat read_audit.tsv alignment_audit.tsv
mv merged.tmp.bam merged.bam
mv merged.tmp.bam.csi merged.bam.csi
touch bam.done
date
