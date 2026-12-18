#!/bin/bash
# Mac only. No Stage 06 process waits for these two additional markers.
set -euo pipefail
cd "$(dirname "$0")"
source lan.sh
bridge_lock
peer_host_id=47
target=/srv/zavitan/Zavitan_T2T_v2_trash47
input=Zavitan_T2T_v2.chr.fa
dest=$base/07_repeat_cent_telo
if [[ -S ${SSH_AUTH_SOCK:-} ]] && ssh-add -l >/dev/null; then echo "agent available"; fi
choose_link
echo "$(date) waiting for .149 polish.done"
await_file 149 "$base/05_polish/polish.done"
choose_link
for name in "$input" "$input.fai"; do
  transfer 149 "$base/05_polish/$name" 47 "$target/$name"
done
remote 47 "set -e; cd $target
  if [[ ! -f production/complete ]] && ! tmux has-session -t '=zav06trash47' 2>/dev/null; then
    tmux new-session -d -s zav06trash47 'cd $target && exec bash scripts/tandem47_run.sh >>tandem47.log 2>&1'
  fi"
echo "$(date) .47 genome staged, monitoring zav06trash47"
while :; do
  state=$(remote 47 "cd $target && if [[ -f production/complete ]]; then echo ready
      elif tmux has-session -t '=zav06trash47' 2>/dev/null; then echo computing
      else echo failed; fi" || echo disconnected)
  case "$state" in
    ready) break ;;
    failed) echo "$(date) .47 stopped before completion, see $target/tandem47.log" >&2; exit 1 ;;
  esac
  sleep 45
done
choose_link
for tool in TRASH TRF; do
  case "$tool" in
    TRASH) marker=trash.done
      files=("all.repeats.from.$input.csv" "Summary.of.repetitive.regions.$input.csv"
             "TRASH_$input.gff3" Zavitan_T2T_v2.regions.bed) ;;
    TRF) marker=trf.done
      files=(Zavitan_T2T_v2.trf.bed Zavitan_T2T_v2.trf_summary.tsv) ;;
  esac
  folder=${tool}_out
  for name in "${files[@]}" chunk_audit.tsv coverage.tsv; do
    transfer 47 "$target/production/whole/$folder/$name" 149 "$dest/$folder/$name"
  done
  remote 149 "cd $dest && touch $marker"
  echo "$(date) $folder delivered, $marker"
done
# Workers remove their own scratch directories, never recursively delete the root.
remote 47 'if test -d /tmp/zavitan_t2t_v2_trash47; then rmdir /tmp/zavitan_t2t_v2_trash47; fi'
