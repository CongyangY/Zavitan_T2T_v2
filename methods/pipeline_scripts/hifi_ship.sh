#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source lan.sh
choose_link
while read -r key lo size; do
  dst=$ssd/reads/$key.fq.gz
  src="dd if=$base/01_data/zavitan_hifi_all.fq.gz iflag=skip_bytes,count_bytes bs=4M skip=$lo count=$size status=none"
  save="cat >$dst.tmp && test \$(stat -c%s $dst.tmp) = $size && mv -f $dst.tmp $dst && touch $ssd/round1/pending/$key"
  if [[ $link == lan ]] && direct "$src | peer '$save'" </dev/null; then
    :
  else
    remote 149 "$src" </dev/null | remote 51 "$save"
  fi
  echo "$(date) delivered $key $size"
done < <(remote 149 "cat $acc/$1")
