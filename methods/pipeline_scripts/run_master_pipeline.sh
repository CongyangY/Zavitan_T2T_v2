#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
SCRIPTS="${BASE}/scripts"
bash "${SCRIPTS}/01_prep_reads_and_yak.sh"

bash "${SCRIPTS}/02_run_assemblies.sh"

bash "${SCRIPTS}/03_scaffold_and_orient.sh"

bash "${SCRIPTS}/04_precision_gapclose.sh"

bash "${SCRIPTS}/05_uniform_polish_and_qc.sh"

bash "${SCRIPTS}/06_repeat_and_tcar_anno.sh"

