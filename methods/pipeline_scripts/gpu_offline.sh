#!/usr/bin/env bash
# Rootless GPU Helixer v0.3.8 (land_plant_v0.3_a_0080.h5 + HelixerPost v0.4.0)
# Isolated on Server 51's NVMe SSD: /srv/zavitan/ssd/Zavitan_T2T_v2_helixer_gpu
# Usage:
#   bash run_helixer_gpu51.sh --setup-only
#   bash run_helixer_gpu51.sh --fasta <in.fa> --out <out.gff3> [--species Zavitan_v2]
set -euo pipefail

ROOT="/srv/zavitan/ssd/Zavitan_T2T_v2_helixer_gpu"
ENV_DIR="${ROOT}/conda_env"
BIN_DIR="${ROOT}/bin"
PLUGIN_DIR="${ROOT}/hdf5_plugins"
MODEL_PATH="${ROOT}/land_plant_v0.3_a_0080.h5"
MAMBA="/srv/zavitan/tools/mambaforge/bin/mamba"
mkdir -p "${ROOT}" "${BIN_DIR}" "${PLUGIN_DIR}"

MODE="run"
FASTA_IN=""
GFF_OUT=""
SPECIES="Zavitan_T2T_v2"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --setup-only) MODE="setup"; shift ;;
    --fasta) FASTA_IN="$2"; shift 2 ;;
    --out) GFF_OUT="$2"; shift 2 ;;
    --species) SPECIES="$2"; shift 2 ;;
    *) echo "Unknown arg: $1"; exit 1 ;;
  esac
done
PY="${ENV_DIR}/bin/python"
NVIDIA_LIBS=$(find "${ENV_DIR}/lib/python3.10/site-packages/nvidia" -maxdepth 2 -type d -name "lib" | paste -sd ":" -)
export PATH="${BIN_DIR}:${ENV_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${NVIDIA_LIBS}:${ENV_DIR}/lib:${LD_LIBRARY_PATH:-}"
if [[ -d "${ENV_DIR}/lib/python3.10/site-packages/nvidia/cuda_nvcc" ]]; then
  export XLA_FLAGS="--xla_gpu_cuda_data_dir=${ENV_DIR}/lib/python3.10/site-packages/nvidia/cuda_nvcc"
fi
export HDF5_PLUGIN_PATH="${PLUGIN_DIR}"
export TF_CPP_MIN_LOG_LEVEL="1"
export TF_FORCE_GPU_ALLOW_GROWTH="true"

HELIXER_PY="${ENV_DIR}/bin/Helixer.py"
if [[ ! -f "${HELIXER_PY}" ]]; then HELIXER_PY="${ROOT}/Helixer/Helixer.py"; fi

# 7. GPU verification & 65 kb smoke test
if [[ ! -f "${ROOT}/.smoke_ok" ]]; then
  echo "[$(date '+%F %T')] Verifying TensorFlow GPU visibility & 65 kb smoke test on RTX 3050..."
  "${PY}" -c "import tensorflow as tf; g=tf.config.list_physical_devices('GPU'); print('Visible GPUs:', g); assert len(g)>=1"
  mkdir -p "${ROOT}/smoke_tmp"
  "${PY}" -c "import random; r=random.Random(42); s=''.join(r.choices('ACGT', k=65000)); open('${ROOT}/smoke_tmp/s.fa','w').write('>chr_test\n'+s+'\n')"
  COMP_MODE="gzip"
  for c in lzf gzip; do
    if "${PY}" "${HELIXER_PY}" \
      --fasta-path "${ROOT}/smoke_tmp/s.fa" \
      --gff-output-path "${ROOT}/smoke_tmp/s_${c}.gff3" \
      --model-filepath "${MODEL_PATH}" \
      --subsequence-length 64152 \
      --species smoke \
      --compression "${c}" \
      --batch-size 8 \
      --post-threads 2 \
      --temporary-dir "${ROOT}/smoke_tmp" $( [[ "${c}" == "gzip" ]] && echo "--compression-threads 2" ); then
      COMP_MODE="${c}"
      echo "${COMP_MODE}" > "${ROOT}/.smoke_ok"
      echo "[$(date '+%F %T')] Helixer v0.3.8 RTX 3050 GPU smoke test PASSED (compression=${COMP_MODE})!"
      break
    fi
  done
  rm -rf "${ROOT}/smoke_tmp"
  if [[ ! -f "${ROOT}/.smoke_ok" ]]; then
    echo "[ERROR] Helixer GPU smoke test failed!" >&2
    exit 1
  fi
fi

if [[ "${MODE}" == "setup" ]]; then
  echo "[$(date '+%F %T')] Setup & GPU smoke test complete."
  exit 0
fi

# 8. Production chromosome/genome inference on RTX 3050 (8 GB VRAM -> batch-size 16 with auto-fallback to 8)
COMP_MODE=$(cat "${ROOT}/.smoke_ok")
WORK_TMP="${ROOT}/tmp_run_$$"
mkdir -p "${WORK_TMP}"
trap 'rm -rf "${WORK_TMP}"' EXIT

for BS in 16 8 4; do
  rm -rf "${WORK_TMP:?}"/*
  rm -f "${GFF_OUT}.tmp"
  EXTRA_ARGS=()
  if [[ "${COMP_MODE}" == "gzip" ]]; then EXTRA_ARGS=(--compression-threads 4); fi
  echo "[$(date '+%F %T')] Running Helixer v0.3.8 on ${FASTA_IN} (batch_size=${BS}, compression=${COMP_MODE})..."
  if "${PY}" "${HELIXER_PY}" \
    --fasta-path "${FASTA_IN}" \
    --gff-output-path "${GFF_OUT}.tmp" \
    --model-filepath "${MODEL_PATH}" \
    --subsequence-length 64152 \
    --species "${SPECIES}" \
    --compression "${COMP_MODE}" \
    --batch-size "${BS}" \
    --post-threads 4 \
    --temporary-dir "${WORK_TMP}" \
    "${EXTRA_ARGS[@]}"; then
    mv "${GFF_OUT}.tmp" "${GFF_OUT}"
    echo "[$(date '+%F %T')] Helixer prediction finished -> ${GFF_OUT}"
    exit 0
  fi
  echo "[WARN] batch_size=${BS} failed, retrying smaller batch size..."
done

echo "[ERROR] All batch sizes failed for ${FASTA_IN}" >&2
exit 1
