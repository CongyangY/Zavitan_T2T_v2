#!/bin/bash
# Mac. Return completed shards while the slower aligners are still working.
set -euo pipefail
cd "$(dirname "$0")"
source lan.sh
bridge_lock
choose_link
copy_worker(){
  local r=$1 w=$2
  local src=$ssd/$r/$w dst=$acc/$r/$w
  if [[ $(remote 149 "if test -f $dst/done; then echo done; fi") == done ]]; then return; fi
  await_file 51 "$src/done"
  for f in counts order emitted.tsv; do
    transfer 51 "$src/$f" 149 "$dst/$f"
  done
  transfer 51 "$src/sorted.bam" 149 "$dst/sorted.bam" md5
  remote 149 "$base/00_env/t2t_tools/bin/samtools quickcheck $dst/sorted.bam && touch $dst/done"
  echo "$(date) $r/$w returned"
}
collect(){
  local r=$1
  copy_worker "$r" b1 & local p1=$!
  copy_worker "$r" b2 & local p2=$!
  wait "$p1"; wait "$p2"
  copy_worker "$r" b3 & local p3=$!
  copy_worker "$r" b4 & local p4=$!
  wait "$p3"; wait "$p4"
  copy_worker "$r" b5
}
collect round1
while true; do
  state=$(remote 149 "cd $base/04_gapclose; if test -f gapfill_verified.done; then echo done; elif test -f accel/round2/remap; then echo remap; fi")
  [[ $state == done ]] && exit 0
  [[ $state == remap ]] && break
  sleep 45
done
for f in ref.fa ref.fa.fai repeat.txt remote.keys; do
  transfer 149 "$acc/round2/$f" 51 "$ssd/round2/$f" md5
done
remote 51 "cd $ssd/round2 && bash ../scripts/hifi_restart.sh b"
collect round2
