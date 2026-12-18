#!/bin/bash
# Run in round2. Reuse exactly the same whole-read files, including the old prefix.
set -euo pipefail
if [[ $1 == b ]]; then n=5; else n=4; fi
# Reserve capacity for other projects and Winnowmap's extra OpenMP/sort threads.
if [[ ! -s worker.threads ]]; then
  # Sample after meryl exits. Its previous 32 CPU threads still count in loadavg.
  while :; do
    free=$(LC_ALL=C vmstat 1 4 | awk -v total="$(nproc)" 'NR>3{idle+=$15}END{print int(total*idle/300)}')
    t=$(( (free-8)*4/(5*n) ))
    (( t >= 8 )) && break
    sleep 45
  done
  (( t <= 24 )) || t=24
  echo "$t" >worker.threads
fi
threads=$(cat worker.threads)
echo "$(date) $1 $n workers x $threads mapping threads"
if [[ ! -f input.ready ]]; then
  mkdir -p pending
  # 12 late Revio parts already exist on both hosts. Shift ~30 Gb from
  # the shared .51 to the two additional .149 workers, without recopying.
  if [[ $1 == b ]]; then
    head -n -12 remote.keys >worker.keys
  else
    cat local.keys >worker.keys
    tail -n 12 remote.keys >>worker.keys
  fi
  while read -r key; do touch "pending/$key"; done <worker.keys
  touch input.ready
fi
for i in $(seq 1 "$n"); do
  w=$1$i
  [[ ! -f $w/done ]] || continue
  if ! tmux has-session -t "=z4remap$w" 2>/dev/null; then
    tmux new-session -c "$PWD" -ds "z4remap$w" "nice -n 5 bash ../scripts/hifi_worker.sh $w $threads >$w.log 2>&1"
  fi
done
