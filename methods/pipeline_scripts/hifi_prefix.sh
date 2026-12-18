#!/bin/bash
set -euo pipefail
export LC_ALL=C
base=/srv/zavitan/work
a=$base/04_gapclose/accel
export PATH=$a/bin:$base/00_env/t2t_tools/bin:$base/scripts/hphase_port:$PATH
cd "$a/prefix"
if [[ $# == 3 ]]; then
  [[ ! -f "$1.ids" ]] || exit 0
  dd if="$base/01_data/zavitan_hifi_all.fq.gz" bs=4M iflag=skip_bytes,count_bytes skip="$2" count="$3" status=none |
    igzip -dc | stage1_filter_hifi "$a/blocklist" 2>"$1.stats" | hifi_stream fq "$1.ids.tmp" >/dev/null
  mv "$1.ids.tmp" "$1.ids"
  exit
fi
head -45 ../ranges.tsv | xargs -P 7 -n 3 bash ../scripts/hifi_prefix.sh
date
