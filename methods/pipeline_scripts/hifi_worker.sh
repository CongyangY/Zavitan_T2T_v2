#!/bin/bash
# Run in round1/ or round2/. A whole member range is claimed by one feeder.
set -euo pipefail
export LC_ALL=C
id=$1
threads=$2
run=$PWD
a=$(dirname "$run")
export TMPDIR=$run
if [[ $a == /srv/zavitan/ssd/* ]]; then
  export PATH=$a/bin:/srv/zavitan/tools/worker/bin:$PATH
else
  base=/srv/zavitan/work
  export PATH=$a/bin:$base/00_env/t2t_tools/bin:$base/scripts/hphase_port:$PATH
fi
export OMP_NUM_THREADS=$threads
mkdir -p pending "$id"
[[ ! -f $id/done ]] || exit 0
exec 9>"$id/lock"
flock -n 9
read_part(){
  local key=$1 start size
  if [[ $a == /srv/zavitan/ssd/* || -f $a/reads/$key.fq.gz ]]; then
    cat "$a/reads/$key.fq.gz"
  else
    read -r start size < <(awk -v k="$key" '$1==k{print $2,$3}' "$a/ranges.tsv")
    dd if="$base/01_data/zavitan_hifi_all.fq.gz" iflag=skip_bytes,count_bytes bs=4M skip="$start" count="$size" status=none
  fi
}
feed(){
  local key part
  shopt -s nullglob
  while true; do
    if [[ -f $id/replay ]]; then
      if ! read -r key <&7; then rm "$id/replay"; continue; fi
    else
      local queue=(pending/[0-9][0-9][0-9])
      if (( ! ${#queue[@]} )); then
        if [[ -f input.ready ]]; then break; fi
        sleep 4
        continue
      fi
      part=${queue[0]}
      key=${part##*/}
      if ! mv "$part" "$id/$key.assigned" 2>/dev/null; then continue; fi
    fi
    echo "$(date +%s) feed $key" >&2
    read_part "$key" | igzip -dc | stage1_filter_hifi "$a/blocklist" 2>"$id/$key.stats" |
      hifi_stream fq "$id/$key.ids"
    echo "$key" >> "$id/order"
  done
}
shopt -s nullglob
assigned=("$id"/*.assigned)
if (( ${#assigned[@]} )); then
  for item in "${assigned[@]}"; do item=${item##*/}; echo "${item%.assigned}"; done > "$id/replay"
  exec 7<"$id/replay"
fi
: > "$id/order"
date +%s > "$id/start"
feed | winnowmap -W repeat.txt -ax map-pb -I 16G -t "$threads" ref.fa - 2>"$id/map.log" |
  hifi_stream sam "$id/emitted.tsv" |
  samtools sort -@ 4 -m 4G -l 3 -T "$run/$id/sort" -o "$id/sorted.tmp.bam" -
samtools quickcheck "$id/sorted.tmp.bam"
while read -r k; do cat "$id/$k.ids"; done <"$id/order" >"$id/input.ids"
awk 'int($2/256)%2==0 && int($2/2048)%2==0 {print $1}' "$id/emitted.tsv" >"$id/primary.ids"
bash "$a/scripts/hifi_finish.sh" "$id"
