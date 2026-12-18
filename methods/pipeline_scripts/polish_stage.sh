#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source lan.sh
choose_link
np=/srv/zavitan/tools/sofw/NextPolish2/target/release/nextPolish2
yak=/srv/zavitan/tools/sofw/mambaforge-pypy3/envs/nextpolish/bin/yak
transfer 149 "$np" 51 "$ssd/bin/nextPolish2"
transfer 149 "$yak" 51 "$ssd/bin/yak"
remote 51 "cd $ssd; chmod +x bin/{yak,nextPolish2}; bin/nextPolish2 --version; bin/yak version"
for k in 21 31; do
  date
  transfer 149 "$base/01_data/survey_k$k.yak" 51 "$ssd/polish/survey_k$k.yak"
done
remote 51 "cd $ssd/polish && touch yak.ready"
date
