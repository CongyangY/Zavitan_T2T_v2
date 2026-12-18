#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
DATA_DIR="${BASE}/01_data"
SCAF_DIR="${BASE}/03_scaffold"
REFS="${SCAF_DIR}/refs"
GAP_DIR="${BASE}/04_gapclose"
POL_DIR="${BASE}/05_polish"
QC_DIR="${BASE}/06_qc"
LOG_DIR="${BASE}/logs"
PORT="${BASE}/scripts/hphase_port"
T2T_BIN="${BASE}/00_env/t2t_tools/bin"

PY="${T2T_BIN}/python3"
MINIMAP2="${T2T_BIN}/minimap2"
WINNOWMAP="${T2T_BIN}/winnowmap"
SAMTOOLS="${T2T_BIN}/samtools"
SEQKIT="${T2T_BIN}/seqkit"
MERYL="${T2T_BIN}/meryl"
LOOKUP="${T2T_BIN}/meryl-lookup"
IGZIP="${T2T_BIN}/igzip"
CRAQ="/srv/zavitan/tools/sofw/CRAQ/bin/craq"
MERQURY="/srv/zavitan/tools/sofw/mambaforge-pypy3/envs/merqury/bin/merqury.sh"
BLASTN="/srv/zavitan/tools/sofw/ncbi-blast-2.15.0+/bin/blastn"
MAKEBLASTDB="/srv/zavitan/tools/sofw/ncbi-blast-2.15.0+/bin/makeblastdb"
BOWTIE2="/usr/bin/bowtie2"
BOWTIE2_BUILD="/usr/bin/bowtie2-build"
THREADS=12
export PYTHONDONTWRITEBYTECODE=1 PATH="$T2T_BIN:$PATH"
export OMP_NUM_THREADS="${THREADS}"

mkdir -p "${POL_DIR}" "${QC_DIR}" "${LOG_DIR}"

GAPFILLED="${GAP_DIR}/primary.gapfilled.fa"
before=before
if [[ -s "$GAP_DIR/primary.verified.fa" ]]; then
  GAPFILLED=$GAP_DIR/primary.verified.fa
  before=before_verified
fi
FINAL_ALL="${POL_DIR}/TdZav_T2T_v2.fa"
FINAL_CHR="${POL_DIR}/Zavitan_T2T_v2.chr.fa"

run_assembly_qc() {
    local label="$1"
    local asm_fa="$2"
    local folder="${QC_DIR}/${label}"
    local work="${folder}/_scratch"
    [[ ! -f "$folder/benchmark.done" ]] || return 0
    mkdir -p "${folder}" "${work}"
    export TMPDIR="${work}"

    local ref_copy="${work}/${label}.fa"
    cp "${asm_fa}" "${ref_copy}"
    "${SAMTOOLS}" faidx "${ref_copy}"

    # 1. Repeat BED
    awk '/^>/{use=($0 ~ /^>(pSc119[.]2|pSc200|pSc250|TaiI|45S_rDNA|5S_rDNA|CentT566|GAA_sat|pAs1)\|/)} use' \
      "${REFS}/zavitan_heterochromatin_probes.fa" > "${work}/sat.fa"
    awk '/^>/{use=($0 ~ /^>(Cereba|Bilby|Quinta)\|/)} use' \
      "${REFS}/zavitan_heterochromatin_probes.fa" > "${work}/retros.fa"
    "${MINIMAP2}" -x asm10 -c -N 50000 -p 0.5 -f 100000 -t "${THREADS}" -I 16G \
      "${ref_copy}" "${work}/retros.fa" > "${work}/retros.paf" 2> "${folder}/retros.log"
    "${MAKEBLASTDB}" -dbtype nucl -in "${ref_copy}" -out "${work}/db" > "${folder}/blastdb.log"
    "${BLASTN}" -task blastn -word_size 11 -evalue 1e-5 -dust no -soft_masking false \
      -query "${work}/sat.fa" -db "${work}/db" -num_threads "${THREADS}" \
      -perc_identity 80 -max_target_seqs 1000000 -outfmt '6 qseqid sseqid sstart send length qlen' \
      | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" repeat-bed --retro-paf "${work}/retros.paf" \
      > "${folder}/repeats.bed"

    # 2. CENH3 peaks
    CENH3_DIR="${DATA_DIR}/CENH3_clean"
    if [[ -s "${CENH3_DIR}/zavitan-CENH3_trim2_1P.fq.gz" ]]; then
      "${BOWTIE2_BUILD}" --threads "${THREADS}" "${ref_copy}" "${work}/bt2" > "${folder}/bt2.log" 2>&1
      for tag in CENH3 input; do
        "${BOWTIE2}" --very-sensitive -p "${THREADS}" -x "${work}/bt2" \
          -1 "${CENH3_DIR}/zavitan-${tag}_trim2_1P.fq.gz" \
          -2 "${CENH3_DIR}/zavitan-${tag}_trim2_2P.fq.gz" 2> "${folder}/bt2_${tag}.log" \
          | "${SAMTOOLS}" view -f 66 -F 3852 -q 20 - \
          | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" fragments > "${work}/${tag}.tsv"
      done
      "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" cenh3 \
        "${ref_copy}" "${work}/CENH3.tsv" "${work}/input.tsv" "${folder}/cenh3.tsv"
    else
      printf "chromosome\tstatus\tn_peaks\tstart\tend\tmidpoint\tleft_arm_bp\tright_arm_bp\tleft_arm_shorter\n" > "${folder}/cenh3.tsv"
    fi

    # 3. Collinearity Marey map & structure metrics
    "${MINIMAP2}" -x sr -c -I 16G -t "${THREADS}" "${ref_copy}" "${REFS}/WEW_new.sunk_probes.fa" \
      > "${work}/marey.paf" 2> "${folder}/marey.log"
    "${PY}" "${PORT}/stage5_qc_benchmark.py" structure \
      "${ref_copy}" "${folder}/repeats.bed" "${folder}/cenh3.tsv" \
      "${REFS}/WEW_new.sunk_markers.tsv" "${work}/marey.paf" "${folder}"

    # 4.Compleasm (offline poales_odb12) & Merqury QV
    "$PY" "$BASE/scripts/stage6_compleasm.py" run -a "${ref_copy}" -o "${folder}/compleasm" -l poales -t "${THREADS}" \
      > "${folder}/compleasm.log" 2>&1

    test -s "$folder/compleasm/summary.txt"
    if [[ -d "${DATA_DIR}/survey_k21.meryl" && -x "${MERQURY}" ]]; then
      mkdir -p "${work}/merqury"
      (
        export PATH="/srv/zavitan/tools/sofw/mambaforge-pypy3/envs/merqury/bin:${T2T_BIN}:${PATH}"
        export MERQURY="/srv/zavitan/tools/sofw/mambaforge-pypy3/envs/merqury/share/merqury"
        cd "${work}/merqury"
        "$MERQURY/merqury.sh" "${DATA_DIR}/survey_k21.meryl" "${ref_copy}" "${label}"
      ) > "${folder}/merqury.log" 2>&1 || true
      mkdir -p "${folder}/merqury"
      rsync -rtm --exclude='*.meryl' "${work}/merqury/" "${folder}/merqury/" || true
    fi

    touch "$folder/benchmark.done"
  }

reference_qc() {
  export TMPDIR=$QC_DIR
  exec 7>>"$QC_DIR/reference.lock"
  flock 7
  if [[ ! -f "${DATA_DIR}/survey_k21.meryl.done" ]]; then
    echo "[$(date '+%F %T')] Building survey_k21.meryl for Merqury QV..."

    "${MERYL}" count k=21 memory=160g threads=8 output "${DATA_DIR}/survey_k21.meryl.tmp" \
      "${DATA_DIR}/zavitan_survey_R1.fq.gz" "${DATA_DIR}/zavitan_survey_R2.fq.gz"

    mv "${DATA_DIR}/survey_k21.meryl.tmp" "${DATA_DIR}/survey_k21.meryl"
    touch "${DATA_DIR}/survey_k21.meryl.done"
  fi

  run_assembly_qc "WEW_new_NG2026" "/srv/zavitan/T-car/data/raw/zavitan_wew/WEW_new.chr.fa"
}
if [[ ${1:-} == reference ]]; then
  reference_qc
  exit 0
fi
test -f "$GAP_DIR/gapfill_verified.done"
if [[ ! -f "$QC_DIR/qc_benchmark.done" ]]; then
  nice -n 15 bash "$0" reference >>"$LOG_DIR/05_reference.log" 2>&1 &
  benchmark_pid=$!
fi

# ==============================================================================
# 1. Uniform NextPolish2 + Non-Degrading yak k21/k31 Per-Sequence Selection
# ==============================================================================
if [[ ! -f "${POL_DIR}/polish.done" ]]; then
  echo "[$(date '+%F %T')] Running NextPolish2 with HiFi BAM + 680 Gb Survey yak k21/k31 DBs..."
  bash "$BASE/scripts/yak_pair.sh" "$before" "$GAPFILLED" 12 &
  before_pid=$!
  bash "$BASE/scripts/polish_prepare.sh" "$GAPFILLED"
  bash "$BASE/scripts/yak_pair.sh" after "$POL_DIR/nextpolish2.candidate.fa" 16
  wait "$before_pid"

  echo "[$(date '+%F %T')] Selecting polished sequences strictly where both k=21 & k=31 k-mer support are non-decreasing..."
  "${PY}" "${PORT}/stage4_local_gapfill.py" select-polish \
    "${GAPFILLED}" "${POL_DIR}/nextpolish2.candidate.fa" \
    "${FINAL_ALL}.partial" "${POL_DIR}/polish_support_audit.tsv" \
    --qv 21 "${POL_DIR}/$before.k21.yak.tsv" "${POL_DIR}/after.k21.yak.tsv" \
    --qv 31 "${POL_DIR}/$before.k31.yak.tsv" "${POL_DIR}/after.k31.yak.tsv"
  mv "${FINAL_ALL}.partial" "${FINAL_ALL}"
  "${SAMTOOLS}" faidx "${FINAL_ALL}"

  # Extract 14 canonical chromosomes (chr1A-chr7B) for Stage 06 annotation & synteny
  "${SEQKIT}" grep -r -p '^chr[1-7][AB]$' "${FINAL_ALL}" > "${FINAL_CHR}.partial"
  mv "${FINAL_CHR}.partial" "${FINAL_CHR}"
  "${SAMTOOLS}" faidx "${FINAL_CHR}"
  test "$(wc -l <"$FINAL_CHR.fai")" = 14
  touch "${POL_DIR}/polish.done"
fi

# ==============================================================================
# 2. Per-Chromosome T2T & Telomere Status Summary + Head-to-Head NG Benchmark
# ==============================================================================
if [[ ! -f "${QC_DIR}/qc_benchmark.done" ]]; then
  echo "[$(date '+%F %T')] Generating per-chromosome T2T gap & telomere report (TdZav_T2T_v2 vs NG 2026 WEW_new)..."
  "${PY}" - "${FINAL_ALL}" "/srv/zavitan/T-car/data/raw/zavitan_wew/WEW_new.chr.fa" \
    "${QC_DIR}/per_chromosome_t2t_comparison.tsv.tmp" <<'PY'
import re, sys
sys.path.insert(0, "/srv/zavitan/work/scripts/hphase_port")
from rye_stage_io import CHROMS, Fasta, write_table
from stage4_local_gapfill import n_runs

v2 = Fasta(sys.argv[1])
v1 = Fasta(sys.argv[2])
rows = []
t2t_v2 = 0
for c in CHROMS:
    len_v2 = v2.records[c][0]
    gaps_v2 = list(n_runs(v2, c))
    len_v1 = v1.records[c][0]
    gaps_v1 = list(n_runs(v1, c))
    l_seq = v2.fetch(c, 0, min(50_000, len_v2))
    r_seq = v2.fetch(c, max(0, len_v2 - 50_000), len_v2)
    l_telo = max((len(m[0]) // 7 for m in re.finditer(r"(?:CCCTAAA)+", l_seq) if m.start() <= 5000), default=0)
    r_telo = max((len(m[0]) // 7 for m in re.finditer(r"(?:TTTAGGG)+", r_seq) if len(r_seq) - m.end() <= 5000), default=0)
    is_gapfree = (len(gaps_v2) == 0)
    is_t2t = is_gapfree and l_telo >= 10 and r_telo >= 10
    if is_gapfree:
        t2t_v2 += 1
    status = "T2T_gapfree_dual_telo" if is_t2t else ("gapfree_0_gaps" if is_gapfree else f"{len(gaps_v2)}_gaps")
    rows.append((c, len_v1, len(gaps_v1), len_v2, len(gaps_v2), sum(b - a for a, b in gaps_v2), l_telo, r_telo, status))

write_table(
    sys.argv[3],
    ("chromosome", "WEW_new_bp", "WEW_new_gaps", "TdZav_v2_bp", "TdZav_v2_gaps", "TdZav_v2_gap_bp", "left_CCCTAAA_units", "right_TTTAGGG_units", "v2_status"),
    rows,
)
print(f"TdZav_T2T_v2 Gap-Free Chromosomes: {t2t_v2}/14")
PY

  mv -f "$QC_DIR/per_chromosome_t2t_comparison.tsv.tmp" "$QC_DIR/per_chromosome_t2t_comparison.tsv"
  wait "$benchmark_pid"
  run_assembly_qc "TdZav_T2T_v2" "${FINAL_ALL}"

  "${PY}" "${PORT}/stage5_qc_benchmark.py" benchmark \
    "${QC_DIR}/ZAVITAN_T2T_BENCHMARK_VS_NG2026.tsv" \
    --metrics TdZav_T2T_v2 "${QC_DIR}/TdZav_T2T_v2/assembly_metrics.tsv" \
    --metrics WEW_new_NG2026 "${QC_DIR}/WEW_new_NG2026/assembly_metrics.tsv"

  touch "${QC_DIR}/qc_benchmark.done"
fi

echo "[$(date '+%F %T')] Stage 05 Polishing & Comprehensive Benchmark QC completed."
