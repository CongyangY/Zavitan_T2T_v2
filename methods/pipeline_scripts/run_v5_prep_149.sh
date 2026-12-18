#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
DATA_DIR="${BASE}/01_data"
SCAF_DIR="${BASE}/03_scaffold/primary"
CACHE="${BASE}/04_gapclose/_paf_cache"
V4_DIR="${BASE}/04_gapclose_v4_test"
V5_DIR="${BASE}/04_gapclose_v5"
PORT="${BASE}/scripts/hphase_port"
T2T_BIN="${BASE}/00_env/t2t_tools/bin"

PY="${T2T_BIN}/python3"
MINIMAP2="${T2T_BIN}/minimap2"
SEQKIT="${T2T_BIN}/seqkit"
IGZIP="${T2T_BIN}/igzip"
THREADS=32
export OMP_NUM_THREADS="${THREADS}"

REF="${SCAF_DIR}/primary.scaffolded.fa"
ORG_REF="${BASE}/03_scaffold/refs/wheat_organelle_refs.fa"
RUTG_GFA="${BASE}/02_assembly/hifiasm_v025/Zavitan_v2.hic.r_utg.gfa"
BLOCKLIST="${DATA_DIR}/pacbio_adapter_blocklist.txt"

mkdir -p "${V5_DIR}/_scratch"
export TMPDIR="${V5_DIR}/_scratch"

if [[ ! -s "${V5_DIR}/closures_after_5ab.json" ]]; then
  echo "[$(date '+%F %T')] [v5-prep] Step 1/4: Running Tier 5a (Option A pure-hifiasm donors) + Tier 5b (raw r_utg graph walk)..."
  "${PY}" -u "${PORT}/stage4_v5_deep_gapclose.py" tier5ab \
    --original "${REF}" \
    --v4-filled "${V4_DIR}/primary.gapfilled.fa" \
    --v4-audit "${V4_DIR}/gapfill_audit.tsv" \
    --v4-term-audit "${V4_DIR}/terminal_bridge_audit.tsv" \
    --sunk "${CACHE}/scaffold.sunk.bed" \
    --probe-tsv "${V4_DIR}/donor_probe_results.tsv" \
    --option-a-fa "${V5_DIR}/option_a_patches.fa" \
    --rutg-gfa "${RUTG_GFA}" \
    --organelle-ref "${ORG_REF}" \
    --minimap2 "${MINIMAP2}" \
    --threads "${THREADS}" \
    --out-dir "${V5_DIR}"
fi

if [[ ! -f "${V5_DIR}/v5_needed.ONT.ids" ]]; then
  echo "[$(date '+%F %T')] [v5-prep] Step 2/4: Single-pass PAF scan for Tier 5c (2-hop unplaced), Tier 5d-1 (chimeric tips) & Tier 5d-2 (Flye pools)..."
  "${PY}" -u "${PORT}/stage4_v5_deep_gapclose.py" scan-paf \
    --original "${REF}" \
    --sunk "${CACHE}/scaffold.sunk.bed" \
    --v4-term-evidence "${V4_DIR}/terminal_bridge_evidence.tsv" \
    --paf HiFi "${CACHE}/hifi.paf" \
    --paf ONT "${CACHE}/ont.paf" \
    --out-dir "${V5_DIR}"
fi

if [[ ! -f "${V5_DIR}/_scratch/extract.done" ]]; then
  echo "[$(date '+%F %T')] [v5-prep] Step 3/4: Extracting ONT UL and clean HiFi reads for Tier 5c & Tier 5d..."
  : > "${V5_DIR}/_scratch/ONT.v5.fq"
  : > "${V5_DIR}/_scratch/HiFi.v5.fq"
  JOBS=()
  if [[ -s "${V5_DIR}/v5_needed.ONT.ids" ]]; then
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_ont_ge30k.fq.gz" | "${SEQKIT}" grep -j 4 -f "${V5_DIR}/v5_needed.ONT.ids" > "${V5_DIR}/_scratch/ONT.v5.fq") &
    JOBS+=("$!")
  fi
  if [[ -s "${V5_DIR}/v5_needed.HiFi.ids" ]]; then
    if grep -Fxf "${BLOCKLIST}" "${V5_DIR}/v5_needed.HiFi.ids" >/dev/null; then
      echo "ERROR: Blocked HiFi read ID detected" >&2; exit 1
    fi
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_hifi_all.fq.gz" | "${SEQKIT}" grep -j 4 -f "${V5_DIR}/v5_needed.HiFi.ids" > "${V5_DIR}/_scratch/HiFi.v5.fq") &
    JOBS+=("$!")
  fi
  for pid in "${JOBS[@]}"; do wait "${pid}"; done
  touch "${V5_DIR}/_scratch/extract.done"
fi

echo "[$(date '+%F %T')] [v5-prep] Step 4/4: Packaging per-gap overhanging read pools for Server 51 128-thread parallel Flye..."
"${PY}" -u "${PORT}/stage4_v5_deep_gapclose.py" stage-flye-bundle \
  --original "${REF}" \
  --hifi-fq "${V5_DIR}/_scratch/HiFi.v5.fq" \
  --ont-fq "${V5_DIR}/_scratch/ONT.v5.fq" \
  --out-dir "${V5_DIR}"

if [[ -f "${V5_DIR}/flye_bundle/manifest.txt" && -s "${V5_DIR}/flye_bundle/manifest.txt" ]]; then
  tar -C "${V5_DIR}" -czf "${V5_DIR}/flye_bundle.tar.gz" flye_bundle
  ls -lh "${V5_DIR}/flye_bundle.tar.gz"
fi

touch "${V5_DIR}/v5_prep.done"
echo "[$(date '+%F %T')] [v5-prep] ALL PREP DONE."
