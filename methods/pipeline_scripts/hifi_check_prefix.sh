#!/bin/bash
# Run from accel/prefix on the three already filtered disk-sort fragments.
set -euo pipefail
export LC_ALL=C
pids=()
for f in part.000{0,1,2}.keep; do
  ../bin/hifi_ids "$f" /dev/null "$f.splits" >"$f.stat" &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
sort -T . --parallel=2 -k1,1 *.keep.splits | awk '
  $1!=last {if(delta) print last,delta;last=$1;delta=0}
  {delta+=$2}END{if(delta) print last,delta}' >split_mismatch.tsv
cat *.keep.stat
wc -l split_mismatch.tsv
test ! -s split_mismatch.tsv
