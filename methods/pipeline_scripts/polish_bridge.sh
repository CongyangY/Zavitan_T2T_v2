#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source lan.sh
bridge_lock
choose_link
pol=$base/05_polish
disk=$ssd/polish
await_file 51 "$disk/yak.ready"
await_file 149 "$base/04_gapclose/gapfill_verified.done"
jobs=()
for group in unplaced long1 long2; do
  await_file 149 "$pol/$group.bam"
  for ext in fa bam; do transfer 149 "$pol/$group.$ext" 51 "$disk/$group.$ext"; done
  if [[ $group == unplaced ]]; then threads=24; else threads=3; fi
  remote 51 "cd $disk && if ! test -s $group.polished.fa && ! tmux has-session -t =z5$group 2>/dev/null; then tmux new -ds z5$group 'nice -n 5 bash ../scripts/polish_worker.sh $group $threads >$group.log 2>&1'; fi"
  (
    await_file 51 "$disk/$group.polished.fa"
    transfer 51 "$disk/$group.polished.fa" 149 "$pol/$group.polished.fa"
    echo "$(date) $group polished sequences delivered"
  ) &
  jobs+=($!)
done
for job in "${jobs[@]}"; do wait "$job"; done
