#!/bin/bash
set -euo pipefail
cd /srv/zavitan/work
printf '%s\n' "$(date) Stage 04d parallel HiFi alignment and depth verification"
bash scripts/04_precision_gapclose.sh
echo "$(date) Stage 05 starts"
bash scripts/05_uniform_polish_and_qc.sh &
qc=$!
until [[ -f 05_polish/polish.done ]]; do
  if ! kill -0 "$qc" 2>/dev/null; then wait "$qc"; exit 1; fi
  sleep 30
done
echo "$(date) Stage 06 starts independently of assembly QC"
bash scripts/06_repeat_and_tcar_anno.sh
wait "$qc"
test -f 06_qc/qc_benchmark.done
test -f 08_gene_tcar/tcar_dual_fusion.done
echo "$(date) Assembly QC and both annotation tracks completed"
