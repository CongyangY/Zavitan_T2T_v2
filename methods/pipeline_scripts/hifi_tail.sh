#!/bin/bash
# The large Revio gzip members are reblocked without changing or filtering records.
set -euo pipefail
export LC_ALL=C
base=/srv/zavitan/work
export PATH=$base/00_env/t2t_tools/bin:$PATH
cd "$base/04_gapclose/accel/reads"
offset=$1
date
dd if="$base/01_data/zavitan_hifi_all.fq.gz" bs=4M iflag=skip_bytes skip="$offset" status=none |
  igzip -dc |
  split -l 600000 -d -a 3 --numeric-suffixes=067 --filter='pigz -p 6 -1 -c > "$FILE.fq.gz.tmp" && mv "$FILE.fq.gz.tmp" "$FILE.fq.gz" && echo "$FILE"' - '' >tail.keys
test -s tail.keys
touch tail.done
date
