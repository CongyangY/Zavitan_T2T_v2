#!/bin/bash
set -euo pipefail
label=$1
threads=$2
base=/srv/zavitan/work
ssd=/srv/zavitan/ssd/Zavitan_T2T_v2_accel51
[[ ! -s $label.polished.fa ]] || exit 0
if [[ $label == local ]]; then
  bam=$base/04_gapclose/hifi.gapfilled.bam
  db=$base/01_data
  np=$HOME/sofw/NextPolish2/target/release/nextPolish2
else
  export PATH=/srv/zavitan/tools/worker/bin:$PATH
  bam=$label.bam
  db=$ssd/polish
  np=$ssd/bin/nextPolish2
  samtools quickcheck "$bam"
  samtools index -c -@ 8 "$bam"
fi
"$np" -t "$threads" "$bam" "$label.fa" "$db/survey_k21.yak" "$db/survey_k31.yak" >"$label.polished.tmp"
diff <(grep '^>' "$label.fa" |cut -d' ' -f1| LC_ALL=C sort) <(grep '^>' "$label.polished.tmp"|cut -d' ' -f1|LC_ALL=C sort)
mv "$label.polished.tmp" "$label.polished.fa"
