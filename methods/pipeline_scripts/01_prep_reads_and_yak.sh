#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
DATA_DIR="${BASE}/01_data"
LOG_DIR="${BASE}/logs"
T2T_BIN="${BASE}/00_env/t2t_tools/bin"
PORT_DIR="${BASE}/scripts/hphase_port"
mkdir -p "${DATA_DIR}" "${LOG_DIR}"

SEQKIT="${T2T_BIN}/seqkit"
IGZIP="${T2T_BIN}/igzip"
PIGZ="${T2T_BIN}/pigz"
MERYL="${T2T_BIN}/meryl"
YAK="/srv/zavitan/tools/sofw/mambaforge-pypy3/envs/nextpolish/bin/yak"
[[ -x "${YAK}" && ! -d "${YAK}" ]] || { echo "ERROR: Valid yak binary not found at ${YAK}" >&2; exit 1; }

echo "[$(date '+%F %T')] Stage 01 started. SEQKIT=${SEQKIT}, YAK=${YAK}, MERYL=${MERYL}"

# 1. Read-only symlinks to verified Zavitan sequencing data
ln -sf /srv/zavitan/input/raw/hifi.fq.gz "${DATA_DIR}/zavitan_hifi_all.fq.gz"
ln -sf /srv/zavitan/input/raw/pass_10k.fastq.gz "${DATA_DIR}/zavitan_ont_ge10k.fq.gz"
ln -sf /srv/zavitan/input/archive/pass.fastq.gz "${DATA_DIR}/zavitan_ont_all.fq.gz"
ln -sf /srv/zavitan/input/raw/hic_R1.fq.gz "${DATA_DIR}/zavitan_hic_R1.fq.gz"
ln -sf /srv/zavitan/input/raw/hic_R2.fq.gz "${DATA_DIR}/zavitan_hic_R2.fq.gz"
ln -sf /srv/zavitan/input/archive/survey/zavitan_survey_1.fq.gz "${DATA_DIR}/zavitan_survey_R1.fq.gz"
ln -sf /srv/zavitan/input/archive/survey/zavitan_survey_2.fq.gz "${DATA_DIR}/zavitan_survey_R2.fq.gz"

# 2. Extract HiFi >= 12 kb
if [[ ! -f "${DATA_DIR}/zavitan_hifi_ge12k.done" ]]; then
  echo "[$(date '+%F %T')] Filtering HiFi reads >= 12 kb..."
  "${IGZIP}" -dc "${DATA_DIR}/zavitan_hifi_all.fq.gz" \
    | "${SEQKIT}" seq -j 16 -m 12000 \
    | "${PIGZ}" -1 -p 32 > "${DATA_DIR}/zavitan_hifi_ge12k.fq.gz.tmp"
  mv "${DATA_DIR}/zavitan_hifi_ge12k.fq.gz.tmp" "${DATA_DIR}/zavitan_hifi_ge12k.fq.gz"
  "${SEQKIT}" stats -a -j 32 "${DATA_DIR}/zavitan_hifi_ge12k.fq.gz" > "${DATA_DIR}/zavitan_hifi_ge12k.stat"
  touch "${DATA_DIR}/zavitan_hifi_ge12k.done"
fi

# 3. Hphase/the source assembly workflow Stage 1 trick: Scan & filter internal PacBio SMRTbell adapters + C2 primers
if [[ ! -f "${DATA_DIR}/hifi_adapter_filter.done" ]]; then
  echo "[$(date '+%F %T')] Scanning full HiFi pool (632.6 Gb) for PacBio SMRTbell concatemers/adapters & filtering >=12kb HiFi..."
  "${IGZIP}" -dc "${DATA_DIR}/zavitan_hifi_all.fq.gz" \
    | "${PORT_DIR}/stage1_scan_filter_hifi" --scan-only --blocklist "${DATA_DIR}/pacbio_adapter_blocklist.txt.tmp" \
    2> "${DATA_DIR}/hifi_all_adapter_metrics.tsv"
  mv "${DATA_DIR}/pacbio_adapter_blocklist.txt.tmp" "${DATA_DIR}/pacbio_adapter_blocklist.txt"

  "${IGZIP}" -dc "${DATA_DIR}/zavitan_hifi_ge12k.fq.gz" \
    | "${PORT_DIR}/stage1_filter_hifi" "${DATA_DIR}/pacbio_adapter_blocklist.txt" \
    2> "${DATA_DIR}/hifi_ge12k_adapter_metrics.tsv" \
    | "${PIGZ}" -1 -p 32 > "${DATA_DIR}/zavitan_hifi_ge12k.clean.fq.gz.tmp"
  mv "${DATA_DIR}/zavitan_hifi_ge12k.clean.fq.gz.tmp" "${DATA_DIR}/zavitan_hifi_ge12k.clean.fq.gz"

  "${T2T_BIN}/python3" - "${DATA_DIR}/hifi_all_adapter_metrics.tsv" "${DATA_DIR}/hifi_ge12k_adapter_metrics.tsv" \
    "${DATA_DIR}/clean_hifi_filtering_qc.tsv" "${DATA_DIR}/hifi_ge12k_hom_cov.txt" <<'PY'
import sys
all_m = open(sys.argv[1]).read().strip().split("\t")
ge12_m = open(sys.argv[2]).read().strip().split("\t")
with open(sys.argv[3], "w") as out:
    out.write("pool\tbefore_reads\tremoved_adapter_reads\tretained_reads\tretained_bp\n")
    out.write("zavitan_hifi_all\t" + "\t".join(all_m) + "\n")
    out.write("zavitan_hifi_ge12k\t" + "\t".join(ge12_m) + "\n")
retained_bp = int(ge12_m[3])
hom_cov = max(30, round(retained_bp / 10_500_000_000))
with open(sys.argv[4], "w") as cov:
    cov.write(f"{hom_cov}\n")
print(f"Adapter filter complete: removed {all_m[1]} reads total ({ge12_m[1]} in >=12kb); clean >=12kb hom_cov={hom_cov}x")
PY
  touch "${DATA_DIR}/hifi_adapter_filter.done"
fi

# 4. Extract ONT Ultra-Long >= 30 kb
if [[ ! -f "${DATA_DIR}/zavitan_ont_ge30k.done" ]]; then
  echo "[$(date '+%F %T')] Filtering ONT Ultra-Long reads >= 30 kb..."
  "${IGZIP}" -dc "${DATA_DIR}/zavitan_ont_ge10k.fq.gz" \
    | "${SEQKIT}" seq -j 16 -m 30000 \
    | "${PIGZ}" -1 -p 32 > "${DATA_DIR}/zavitan_ont_ge30k.fq.gz.tmp"
  mv "${DATA_DIR}/zavitan_ont_ge30k.fq.gz.tmp" "${DATA_DIR}/zavitan_ont_ge30k.fq.gz"
  "${SEQKIT}" stats -a -j 32 "${DATA_DIR}/zavitan_ont_ge30k.fq.gz" > "${DATA_DIR}/zavitan_ont_ge30k.stat"
  touch "${DATA_DIR}/zavitan_ont_ge30k.done"
fi

# 5. Build Survey Illumina yak k-mer databases (k=21 & k=31) for NextPolish2 + select-polish
if [[ ! -f "${DATA_DIR}/survey_k21.yak.done" ]]; then
  echo "[$(date '+%F %T')] Building survey_k21.yak from 680 Gb Zavitan Illumina WGS..."
  "${YAK}" count -k 21 -b 37 -t 64 -o "${DATA_DIR}/survey_k21.yak.tmp" \
    <("${IGZIP}" -dc "${DATA_DIR}/zavitan_survey_R1.fq.gz" "${DATA_DIR}/zavitan_survey_R2.fq.gz") \
    <("${IGZIP}" -dc "${DATA_DIR}/zavitan_survey_R1.fq.gz" "${DATA_DIR}/zavitan_survey_R2.fq.gz")
  mv "${DATA_DIR}/survey_k21.yak.tmp" "${DATA_DIR}/survey_k21.yak"
  touch "${DATA_DIR}/survey_k21.yak.done"
fi

if [[ ! -f "${DATA_DIR}/survey_k31.yak.done" ]]; then
  echo "[$(date '+%F %T')] Building survey_k31.yak from 680 Gb Zavitan Illumina WGS..."
  "${YAK}" count -k 31 -b 37 -t 64 -o "${DATA_DIR}/survey_k31.yak.tmp" \
    <("${IGZIP}" -dc "${DATA_DIR}/zavitan_survey_R1.fq.gz" "${DATA_DIR}/zavitan_survey_R2.fq.gz") \
    <("${IGZIP}" -dc "${DATA_DIR}/zavitan_survey_R1.fq.gz" "${DATA_DIR}/zavitan_survey_R2.fq.gz")
  mv "${DATA_DIR}/survey_k31.yak.tmp" "${DATA_DIR}/survey_k31.yak"
  touch "${DATA_DIR}/survey_k31.yak.done"
fi

echo "[$(date '+%F %T')] Stage 01 completed successfully."
