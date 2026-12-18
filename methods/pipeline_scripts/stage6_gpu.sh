#!/bin/bash
set -euo pipefail
cd /srv/zavitan/ssd/Zavitan_T2T_v2_eviann51/production
[[ ! -f helixer.done ]] || exit 0
mkdir -p hx
cd hx
export PYTHONDONTWRITEBYTECODE=1
echo '##gff-version 3' >merged.gff3.tmp
for ch in chr{1..7}{A,B}; do
  if [[ ! -s $ch.gff3 ]]; then
    "$HOME/mambaforge/bin/samtools" faidx ../genome.fa "$ch" >"$ch.fa.tmp"
    mv -f "$ch.fa.tmp" "$ch.fa"
    bash ../../hybrid/gpu_offline.sh --fasta "$PWD/$ch.fa" --out "$PWD/$ch.gff3" --species "Zavitan_v2_$ch"
  fi
  grep -q $'\tCDS\t' "$ch.gff3"
  grep -v '^#' "$ch.gff3" >>merged.gff3.tmp
done
mv -f merged.gff3.tmp merged.gff3
touch ../helixer.done
