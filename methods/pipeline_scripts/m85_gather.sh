#!/bin/bash
# From 04_gapclose/m85, wait for the complete scan, not just the first two candidates.
set -euo pipefail
export LC_ALL=C PATH=$PWD/../../00_env/t2t_tools/bin:$PATH PYTHONPATH=$PWD/../../scripts/hphase_port PYTHONDONTWRITEBYTECODE=1
for src in ont_all_windows ont; do
  [[ ! -f $src.names ]] || continue
  until [[ -f $src.anch ]];do sleep 10;done
  echo "$(date) reading $src"
  python3 -c "from competitive_ont import source_table;source_table('$src.anch','anchors','$src.names.tmp')"
  mv "$src.names.tmp" "$src.names"
  wc -l "$src.names"
done
until [[ -f all.ready ]];do sleep 15;done
if [[ -s missing.fa ]]; then
while read -r f n bp; do
  part=${f#all/}
  until [[ -f fresh/${part%.fa}.paf ]];do sleep 10;done
done <input.log
fi
echo "$(date) all window alignments available"
python3 -c "from competitive_ont import *; gather(Path('.'))"
mkdir -p hits
cut -d' ' -f1 input.log | xargs -P 6 -n1 bash -ec '
  awk '\''NR==FNR{wanted[$1];next} /^>/{ok=$1 in wanted} ok{print}'\'' spanning.ids "$1" >"hits/${1##*/}"
' bash
cat hits/*.fa >hits.tmp
python3 -c "from competitive_ont import *;dedup(Path('.'),'hits.tmp')"
until [[ -s genome.mmi ]]; do sleep 5;done
minimap2 -x map-ont -k 17 -w 15 -f 100 -c --secondary=no -K 2G -I 24G -t 76 \
    genome.mmi spanning.fa >competitive.tmp 2>competitive.log
mv competitive.tmp competitive.paf
date
