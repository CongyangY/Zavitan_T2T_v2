#!/bin/bash
set -euo pipefail
export LC_ALL=C
cd /srv/zavitan/work/04_gapclose/accel/prefix
export PATH=$PWD/../../../00_env/t2t_tools/bin:$PATH
until [[ $(ls [0-9][0-9][0-9].ids |wc -l) == 45 ]]; do sleep 10; done
python3 ../scripts/hifi_rescue.py >rescue.tsv
cat rescue.tsv
while read -r key; do touch "../round1/pending/$key"; done < redo
for f in part.*.bam; do
  stem=${f%.bam}
  if [[ -s $stem.exclude ]]; then
    samtools view -@ 8 -N "^$stem.exclude" -b -o "$stem.keep.tmp" "$f"
    samtools quickcheck "$stem.keep.tmp"
    mv "$stem.keep.tmp" "$stem.keep"
  else
    ln "$f" "$stem.keep"
  fi
done
bash ../scripts/hifi_check_prefix.sh >split_check.log
touch done
date
