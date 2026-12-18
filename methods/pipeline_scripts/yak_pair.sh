#!/bin/bash
set -euo pipefail
base=/srv/zavitan/work
yak=/srv/zavitan/tools/sofw/mambaforge-pypy3/envs/nextpolish/bin/yak
cd "$base/05_polish"
exec 8>>"$1.lock"
flock 8
pids=()
for k in 21 31; do
  f="$1.k$k.yak.tsv"
  if [[ ! -s $f || $2 -nt $f ]]; then
    (
      "$yak" qv -t "$3" -p -l 0 "$base/01_data/survey_k$k.yak" "$2" >"$f.tmp" 2>"$f.log"
      awk '$1=="SQ"{n++}END{exit !n}' "$f.tmp"
      mv "$f.tmp" "$f"
    ) &
    pids+=("$!")
  fi
done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=1; done
exit "$status"
