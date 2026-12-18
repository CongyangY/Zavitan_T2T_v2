#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
DATA_DIR="${BASE}/01_data"
ASM_DIR="${BASE}/02_assembly"
LOG_DIR="${BASE}/logs"
T2T_ENV="${BASE}/00_env/t2t_tools"
HIFIASM="${BASE}/00_env/hifiasm-0.25.0/hifiasm"
mkdir -p "${ASM_DIR}/hifiasm_v025" "${LOG_DIR}"

# Ensure Stage 01 PacBio SMRTbell adapter filtering has run even if Stage 01 started under older script
if [[ ! -f "${DATA_DIR}/hifi_adapter_filter.done" ]]; then
  bash "${BASE}/scripts/01_prep_reads_and_yak.sh"
fi

wait_for_ram() {
  local need_gb="$1"
  while true; do
    local avail_gb
    avail_gb=$(awk '/MemAvailable/ {printf "%d", $2/1024/1024}' /proc/meminfo)
    if (( avail_gb >= need_gb )); then
      echo "[$(date '+%F %T')] RAM check passed: MemAvailable=${avail_gb} GiB >= ${need_gb} GiB."
      break
    fi
    echo "[$(date '+%F %T')] Waiting for concurrent job to release RAM (MemAvailable=${avail_gb} GiB < ${need_gb} GiB)..."
    sleep 180
  done
}

HOM_COV=$(tr -d ' \n\r' < "${DATA_DIR}/hifi_ge12k_hom_cov.txt")
CLEAN_HIFI="${DATA_DIR}/zavitan_hifi_ge12k.clean.fq.gz"
[[ -s "${CLEAN_HIFI}" ]] || { echo "ERROR: Missing adapter-cleaned HiFi ${CLEAN_HIFI}" >&2; exit 1; }

# ==============================================================================
# 1. Flagship Primary Assembly: hifiasm 0.25.0-r726 (Hphase/the source assembly workflow T2T formula)
#    - -l0: strictly disable diploid purging on homozygous inbred Zavitan
#    - --hom-cov ${HOM_COV}: prevent legacy 2x (117x) misestimation
#    - --telo-m CCCTAAA: canonical 5'-end plant telomere motif
#    - --ul-rate 0.12 --ul-cut 30000: integrate Q10 ONT UL cleanly
# ==============================================================================
HIFIASM_PREF="${ASM_DIR}/hifiasm_v025/Zavitan_v2"
if [[ ! -f "${ASM_DIR}/hifiasm_v025/hifiasm.done" ]]; then
  wait_for_ram 650
  echo "[$(date '+%F %T')] Launching hifiasm 0.25.0-r726 (--hom-cov ${HOM_COV}, -l0, --telo-m CCCTAAA)..."
  /usr/bin/time -v -o "${LOG_DIR}/02a_hifiasm.time" \
    "${HIFIASM}" \
      -o "${HIFIASM_PREF}" \
      -t 104 -f38 -l0 \
      --hg-size 10500m \
      --hom-cov "${HOM_COV}" \
      --telo-m CCCTAAA \
      --ul-rate 0.12 \
      --ul-cut 30000 \
      --ul "${DATA_DIR}/zavitan_ont_ge10k.fq.gz" \
      "${CLEAN_HIFI}" \
    > "${LOG_DIR}/02a_hifiasm.log" 2>&1

  # Verify primary, hap1, hap2, and unitig GFAs exist
  P_GFA=""
  for cand in "${HIFIASM_PREF}.hic.p_ctg.gfa" "${HIFIASM_PREF}.bp.p_ctg.gfa"; do
    [[ -s "${cand}" ]] && { P_GFA="${cand}"; break; }
  done
  [[ -n "${P_GFA}" ]] || { echo "ERROR: hifiasm did not emit p_ctg.gfa" >&2; exit 1; }
  ln -sfn "${P_GFA}" "${ASM_DIR}/hifiasm_v025/primary.raw.gfa"

  if [[ -s "${HIFIASM_PREF}.hic.hap1.p_ctg.gfa" ]]; then
    ln -sfn "${HIFIASM_PREF}.hic.hap1.p_ctg.gfa" "${ASM_DIR}/hifiasm_v025/hap1.raw.gfa"
  elif [[ -s "${HIFIASM_PREF}.bp.hap1.p_ctg.gfa" ]]; then
    ln -sfn "${HIFIASM_PREF}.bp.hap1.p_ctg.gfa" "${ASM_DIR}/hifiasm_v025/hap1.raw.gfa"
  else
    ln -sfn "${HIFIASM_PREF}.bp.p_ctg.gfa" "${ASM_DIR}/hifiasm_v025/hap1.raw.gfa"
  fi
  if [[ -s "${HIFIASM_PREF}.hic.hap2.p_ctg.gfa" ]]; then
    ln -sfn "${HIFIASM_PREF}.hic.hap2.p_ctg.gfa" "${ASM_DIR}/hifiasm_v025/hap2.raw.gfa"
  elif [[ -s "${HIFIASM_PREF}.bp.hap2.p_ctg.gfa" ]]; then
    ln -sfn "${HIFIASM_PREF}.bp.hap2.p_ctg.gfa" "${ASM_DIR}/hifiasm_v025/hap2.raw.gfa"
  else
    ln -sfn "${HIFIASM_PREF}.bp.a_ctg.gfa" "${ASM_DIR}/hifiasm_v025/hap2.raw.gfa"
  fi
  if [[ -s "${HIFIASM_PREF}.hic.p_utg.gfa" ]]; then
    ln -sfn "${HIFIASM_PREF}.hic.p_utg.gfa" "${ASM_DIR}/hifiasm_v025/p_utg.raw.gfa"
  else
    ln -sfn "${HIFIASM_PREF}.bp.p_utg.gfa" "${ASM_DIR}/hifiasm_v025/p_utg.raw.gfa"
  fi
  for raw_gfa in primary.raw.gfa hap1.raw.gfa hap2.raw.gfa p_utg.raw.gfa; do
    [[ -s "${ASM_DIR}/hifiasm_v025/${raw_gfa}" ]] || { echo "ERROR: Missing GFA target for ${raw_gfa}" >&2; exit 1; }
  done

  # Remove large intermediate *.bin files ONLY after verifying all output GFAs are non-empty, or retain p_utg/ec if space allows
  df -h "${BASE}"
  touch "${ASM_DIR}/hifiasm_v025/hifiasm.done"
  echo "[$(date '+%F %T')] hifiasm 0.25.0-r726 completed."
fi

# ==============================================================================
