#!/bin/bash
# One RepeatMasker process per complete chromosome. No interval clipping or stitching.
set -euo pipefail
out=$1
ref=$2
if [[ $out == /srv/zavitan/ssd/* ]]; then
  rm51=/srv/zavitan/ssd/Zavitan_T2T_v2_hite51
  export PATH=$rm51/share/RepeatMasker:$rm51/bin:$HOME/mambaforge/bin:/usr/bin:/bin
  lib=$rm51/lib.fa
else
  export PATH=$HOME/sofw/mambaforge-pypy3/envs/HiTE/bin:$PATH
  lib=/srv/zavitan/input/raw/hifiasm_new/5_anno/HiTE/confident_TE.cons.fa
fi
if [[ $# == 4 ]]; then
  dir=$out/shards/$3
  mkdir -p "$dir"
  cd "$dir"
  [[ ! -f done ]] || exit 0
  export TMPDIR=$dir
  cp "$lib" lib.fa
  RepeatMasker -pa "$4" -gff -lib lib.fa HiTE.fa >mask.log 2>&1
  for ext in out out.gff tbl; do test -s "HiTE.fa.$ext"; done
  tail -n +4 HiTE.fa.out | awk -v ch="$3" 'NF && $5!=ch{exit 1}END{if(NR==0)exit 1}'
  touch done
  exit 0
fi
mkdir -p "$out/shards"
exec 8>>"$out/mask.lock"
flock 8
free=$(( $(nproc) - $(cut -d. -f1 /proc/loadavg) - 6 ))
if [[ $out == /srv/zavitan/ssd/* ]]; then
  chroms=(chr1B chr2A chr2B chr3A chr3B chr4A chr5B chr6B chr7A chr7B)
  # EviAnn shares this host. Reserve cores for its read mapping.
  free=$((free/3))
else
  chroms=(chr1A chr4B chr5A chr6A)
  free=$((free*2/3))
fi
jobs=$((free/4))
((jobs<2)) && jobs=2
((jobs>${#chroms[@]})) && jobs=${#chroms[@]}
pa=$((free/(4*jobs)))
((pa<1)) && pa=1
((pa>4)) && pa=4
echo "$(date) $jobs chromosomes concurrently, -pa $pa each"
todo=()
for ch in "${chroms[@]}"; do
  [[ ! -f $out/shards/$ch/done ]] || continue
  mkdir -p "$out/shards/$ch"
  if [[ ! -s $out/shards/$ch/HiTE.fa ]]; then
    samtools faidx "$ref" "$ch" >"$out/shards/$ch/HiTE.fa.tmp"
    mv -f "$out/shards/$ch/HiTE.fa.tmp" "$out/shards/$ch/HiTE.fa"
  fi
  todo+=("$ch")
done
if (( ${#todo[@]} )); then
  printf '%s\n' "${todo[@]}" | xargs -P "$jobs" -I {} bash "$0" "$out" "$ref" {} "$pa"
fi
