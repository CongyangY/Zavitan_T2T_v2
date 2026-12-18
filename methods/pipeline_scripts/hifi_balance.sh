#!/bin/bash
# Mac coordinator. Throttle the queues to allow faster workers to pick up more work.
set -euo pipefail
cd "$(dirname "$0")"
source lan.sh
choose_link
await_file 149 "$acc/prefix/redo"
while true; do
  key=$(remote 149 "cd $acc; touch routed; awk 'FILENAME==ARGV[1]{seen[\$1];next}! (\$1 in seen){print \$1;exit}' routed reads/tail.keys")
  if [[ -z $key ]]; then
    if [[ $(remote 149 "cd $acc && if test -f reads/tail.done && cmp -s reads/tail.keys routed; then echo end; fi") == end ]]; then break; fi
    sleep 25
    continue
  fi
  na=$(remote 149 "ls $acc/round1/pending |wc -l")
  nb=$(remote 51 "ls $ssd/round1/pending |wc -l")
  if (( na>=5 && nb>=20 )); then sleep 120; continue; fi
  if (( na*4 < nb || na==0 )); then
    host=149
    dir=$acc
  else
    host=51
    dir=$ssd
    transfer 149 "$acc/reads/$key.fq.gz" 51 "$ssd/reads/$key.fq.gz"
  fi
  remote "$host" "cd $dir/round1; if ! ls ?[1-5]/$key.assigned >/dev/null 2>&1; then touch pending/$key; fi"
  remote 149 "echo $key >>$acc/routed"
  echo "$(date) $key -> $host (queue $na/$nb)"
done
remote 149 "cd $acc; { cut -f1 ranges.tsv; cat reads/tail.keys; } >all.keys && touch round1/input.ready"
remote 51 "touch $ssd/round1/input.ready"
echo "$(date) all input dispatched"
