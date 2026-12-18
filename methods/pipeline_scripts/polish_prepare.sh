#!/bin/bash
set -euo pipefail
base=/srv/zavitan/work
export PATH=$base/00_env/t2t_tools/bin:$PATH LC_ALL=C
cd "$base/05_polish"
ref=$1
# Keep chromosome names unchanged for indexed BAM fetches, including unplaced contigs.
awk '/^chr[1-7][AB]\t/{print $2,$1}' "$ref.fai" |sort -nr |awk '{print $2}' >chromosomes
test "$(wc -l <chromosomes)" = 14
sed -n '9,14p' chromosomes >local.ids
awk 'NR<=8 && NR%2' chromosomes >long1.ids
awk 'NR<=8 && NR%2==0' chromosomes >long2.ids
awk '!/^chr[1-7][AB]\t/{print $1}' "$ref.fai" >unplaced.ids
for group in local unplaced long1 long2; do
  if [[ ! -s $group.fa ]]; then
    samtools faidx -r "$group.ids" "$ref" >"$group.fa.tmp"
    mv "$group.fa.tmp" "$group.fa"
  fi
  if [[ $group == local ]]; then
    nice -n 5 bash "$base/scripts/polish_worker.sh" local 4 >local.log 2>&1 &
    localpid=$!
    continue
  fi
  if [[ ! -s $group.bam ]]; then
    awk 'NR==FNR{g[$1];next} $1 in g {print $1,0,$2}' OFS='\t' "$group.ids" "$ref.fai" >"$group.bed"
    samtools view -M -L "$group.bed" -@ 10 -b -o "$group.tmp.bam" "$base/04_gapclose/hifi.gapfilled.bam"
    samtools quickcheck "$group.tmp.bam"
    mv "$group.tmp.bam" "$group.bam"
  fi
done
wait "$localpid"
for group in unplaced long1 long2; do
  until [[ -s $group.polished.fa ]]; do sleep 45; done
done
cat {local,long1,long2,unplaced}.polished.fa >nextpolish2.candidate.tmp
samtools faidx nextpolish2.candidate.tmp
diff <(cut -f1 "$ref.fai"|sort) <(cut -f1 nextpolish2.candidate.tmp.fai|sort)
mv nextpolish2.candidate.tmp nextpolish2.candidate.fa
mv nextpolish2.candidate.tmp.fai nextpolish2.candidate.fa.fai
