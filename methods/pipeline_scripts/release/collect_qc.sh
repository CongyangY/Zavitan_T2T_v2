#!/usr/bin/env bash
set -euo pipefail
mkdir -p derived
for k in TdZav_T2T_v2 WEW_new_NG2026;do
  q=../06_qc/$k
  d=derived/$k
  mkdir -p "$d"
  cp "$q"/{n_gaps,cenh3,telomeres,marey_marker_placements,repeat_partition}.tsv "$d/"
  cp "$q/_scratch/$k.fa.fai" "$d/assembly.fai"
  cp "$q/merqury/$k.$k.qv" "$d/chr.qv"
done
cp ../06_qc/TdZav_T2T_v2/_scratch/{CENH3,input}.tsv derived/
awk -F'[=;\t]' '$3=="gene" {print $10"\t"$12"\t"$1"\t"$4"\t"$5}' "$OLD_GFF" >derived/old_ids.tsv
head -2 derived/old_ids.tsv
wc -l derived/old_ids.tsv
