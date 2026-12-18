#!/bin/bash
# Mac. Start all three .51 jobs once, then return evidence independently.
set -euo pipefail
cd "$(dirname "$0")"
source lan.sh
bridge_lock
choose_link
hite=/srv/zavitan/ssd/Zavitan_T2T_v2_hite51/production
out=$base/07_repeat_cent_telo/HiTE_out
echo "$(date) waiting for polish.done"
await_file 149 "$base/05_polish/polish.done"
remote 149 "mkdir -p $gene/eviann $gene/helixer_raw $out/shards"
remote 51 "mkdir -p $prod $hite"
transfer 149 "$base/05_polish/Zavitan_T2T_v2.chr.fa" 51 "$prod/genome.fa"
remote 51 "bash $root/stage6_dispatch.sh"
(
  await_file 51 "$prod/helixer.done"
  transfer 51 "$prod/hx/merged.gff3" 149 "$gene/helixer_raw/Zavitan_v2.helixer_14chr.gff3"
  remote 149 "touch $gene/helixer_gpu51.done"
  echo "$(date) Helixer delivered"
) &
gpu=$!
(
  for ch in chr1B chr2A chr2B chr3A chr3B chr4A chr5B chr6B chr7A chr7B; do
    await_file 51 "$hite/shards/$ch/done"
    for ext in out out.gff tbl; do
      transfer 51 "$hite/shards/$ch/HiTE.fa.$ext" 149 "$out/shards/$ch/HiTE.fa.$ext"
    done
    remote 149 "touch $out/shards/$ch/done"
    echo "$(date) $ch RepeatMasker delivered"
  done
) &
mask=$!
await_file 51 "$prod/eviann.done"
for ext in proteins.fasta transcripts.fasta pseudo_label.gff functional_note.pseudo_label.gff functional_note.proteins.fasta functional_note.transcripts.fasta; do
  transfer 51 "$prod/genome.fa.$ext" 149 "$gene/eviann/genome.fa.$ext"
done
remote 149 "touch $gene/eviann.done"
echo "$(date) EviAnn delivered"
wait "$gpu"
wait "$mask"
echo "$(date) both backbones and all .51 repeat shards delivered"
