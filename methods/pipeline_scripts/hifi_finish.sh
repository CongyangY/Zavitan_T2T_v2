#!/bin/bash
set -euo pipefail
export LC_ALL=C
cd "$1"
if [[ ${2:-} == wait ]]; then
  exec 8>>lock
  flock 8
fi
[[ ! -f done ]] || exit 0
test -s primary.ids
test -s input.ids
samtools quickcheck sorted.tmp.bam
# Winnowmap emits queries out of order within each parallel batch.
sort -T . -S 2G --parallel=3 input.ids >input.sorted
sort -T . -S 2G --parallel=3 primary.ids >primary.sorted
cmp input.sorted primary.sorted
awk '{n+=$1;r+=$2;t+=$3;b+=$4}END{print n,r,t,b}' OFS='\t' ./*.stats >counts
[[ $(wc -l <input.ids) == $(cut -f3 counts) ]]
mv sorted.tmp.bam sorted.bam
touch done
date
