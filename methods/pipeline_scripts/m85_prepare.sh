#!/bin/bash
# Run in 04_gapclose/m85 after the round-one HiFi audit. All upstream reads are read-only.
set -euo pipefail
export LC_ALL=C PATH=$PWD/../../00_env/t2t_tools/bin:$PATH PYTHONPATH=$PWD/../../scripts/hphase_port PYTHONDONTWRITEBYTECODE=1 TMPDIR=$PWD
scripts=$PWD/../../scripts
mkdir -p all
if [[ ! -s ../patch_depth_audit.hifi_only.tsv ]]; then
  python3 -c "from competitive_ont import *;measure_hifi(Path('..'), '../../03_scaffold/primary/primary.scaffolded.fa')"
fi
if [[ ! -s genome.mmi ]]; then
  minimap2 -x map-ont -k 17 -w 15 -f 100 -I 24G -t 16 -d genome.mmi.tmp ../primary.gapfilled.fa 2>genome.idx.log
  mv genome.mmi.tmp genome.mmi
fi
python3 -c "from competitive_ont import *;prepare(Path('..'), '../../03_scaffold/primary/primary.scaffolded.fa');cache(Path('..'))"
minimap2 -x map-ont -k17 -w15 -I24G -f100 --secondary=no -c -t 48 edit_windows.fa cached.fa >cache.paf 2>cache.log
python3 -c 'from competitive_ont import initial_candidates;initial_candidates()'
jobs=()
if [[ ! -f all.ready ]]; then
  (igzip -dc ../../01_data/zavitan_ont_all.fq.gz | awk -f "$scripts/m85_split.awk" >input.log && touch all.ready) &
  jobs+=("$!")
fi
g++ -O3 -std=c++17 "$scripts/m85_pick.cpp" -o pick
(
  for f in ont_all_windows ont; do
    if [[ ! -f $f.anch ]]; then
      ./pick anchors <"../_scratch/$f.paf" >"$f.anch.tmp"
      mv "$f.anch.tmp" "$f.anch"
    fi
  done
) &
jobs+=("$!")
if [[ -s missing.fa ]]; then
  for i in 0 1 2; do
    bash "$scripts/m85_screen.sh" "$i" 3 26 >"screen$i.log" 2>&1 &
    jobs+=("$!")
  done
fi
for pid in "${jobs[@]}"; do wait "$pid"; done
bash "$scripts/m85_gather.sh" >gather.log 2>&1
