#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
DATA_DIR="${BASE}/01_data"
ORG_DIR="${BASE}/02_organelle_filter"
SCAF_DIR="${BASE}/03_scaffold/primary"
GAP_DIR="${BASE}/04_gapclose"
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
ABPOA="${T2T_BIN}/abpoa"
MOSDEPTH="${T2T_BIN}/mosdepth"
IGZIP="${T2T_BIN}/igzip"
THREADS=96
export OMP_NUM_THREADS="${THREADS}"

REF="${SCAF_DIR}/primary.scaffolded.fa"
AGP="${SCAF_DIR}/primary.scaffolded.agp"
BLOCKLIST="${DATA_DIR}/pacbio_adapter_blocklist.txt"
mkdir -p "${GAP_DIR}/_scratch" "${LOG_DIR}"
SCRATCH="${GAP_DIR}/_scratch"
export TMPDIR="${SCRATCH}"

stream_clean_hifi() {
  "${IGZIP}" -dc "${DATA_DIR}/zavitan_hifi_all.fq.gz" | "${PORT}/stage1_filter_hifi" "${BLOCKLIST}"
}

if [[ ! -f "${GAP_DIR}/gapfill_verified.done" ]]; then
  if [[ ! -f "${GAP_DIR}/gapfill_sequence.done" ]]; then
    echo "[$(date '+%F %T')] Stage 04: Building SUNk & Winnowmap k=15 indices on super-scaffolded genome..."
  rm -rf "${SCRATCH}/scaf.k31.meryl" "${SCRATCH}/scaf.unique.meryl" "${SCRATCH}/scaf.k15.meryl"
  "${MERYL}" count k=31 threads="${THREADS}" memory=72g output "${SCRATCH}/scaf.k31.meryl" "${REF}"
  "${MERYL}" equal-to 1 "${SCRATCH}/scaf.k31.meryl" output "${SCRATCH}/scaf.unique.meryl"
  "${LOOKUP}" -bed -sequence "${REF}" -output /dev/stdout -mers "${SCRATCH}/scaf.unique.meryl" \
    | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" merge-sunk > "${SCRATCH}/scaffold.sunk.bed"
  rm -rf "${SCRATCH}/scaf.k31.meryl" "${SCRATCH}/scaf.unique.meryl"

  "${MERYL}" count k=15 threads="${THREADS}" memory=48g output "${SCRATCH}/scaf.k15.meryl" "${REF}"
  "${MERYL}" print greater-than distinct=0.9998 "${SCRATCH}/scaf.k15.meryl" > "${SCRATCH}/scaffold.repetitive.txt"
  rm -rf "${SCRATCH}/scaf.k15.meryl"

  echo "[$(date '+%F %T')] Mapping ONT >=30kb & adapter-cleaned full HiFi (632.6 Gb) via Winnowmap..."
  "${WINNOWMAP}" -W "${SCRATCH}/scaffold.repetitive.txt" -x map-ont -I 16G -c -t "${THREADS}" \
    "${REF}" "${DATA_DIR}/zavitan_ont_ge30k.fq.gz" > "${SCRATCH}/ont.paf" 2> "${LOG_DIR}/04a_winnow_ont.log"
  stream_clean_hifi | "${WINNOWMAP}" -W "${SCRATCH}/scaffold.repetitive.txt" -x map-pb -I 16G -c -t "${THREADS}" \
    "${REF}" - > "${SCRATCH}/hifi.paf" 2> "${LOG_DIR}/04b_winnow_hifi.log"

  echo "[$(date '+%F %T')] Extracting +-120kb gap/terminal windows & recalling 100% uncut ONT pool (327.4 Gb)..."
  "${PY}" "${PORT}/stage4_local_gapfill.py" gap-windows "${REF}" \
    "${SCRATCH}/gap_windows.fa" "${SCRATCH}/gap_windows.bed" --terminal
  "${MINIMAP2}" -x map-ont -c -I 16G -t "${THREADS}" \
    "${SCRATCH}/gap_windows.fa" "${DATA_DIR}/zavitan_ont_all.fq.gz" \
    > "${SCRATCH}/ont_windows.raw.paf" 2> "${LOG_DIR}/04c_ont_all_windows.log"
  "${PY}" "${PORT}/stage4_local_gapfill.py" lift-window-paf \
    "${SCRATCH}/ont_windows.raw.paf" "${REF}" "${SCRATCH}/ont_all_windows.paf"
  rm -f "${SCRATCH}/ont_windows.raw.paf"

  echo "[$(date '+%F %T')] Collecting split & spanning long-read bridges across ONT, HiFi & ONT_ALL..."
  "${PY}" "${PORT}/stage4_local_gapfill.py" collect \
    "${REF}" "${SCRATCH}/scaffold.sunk.bed" "${GAP_DIR}/gap_bridge_evidence.tsv" \
    --split-reads --min-reads 1 --max-patch 150000 \
    --terminal-evidence "${GAP_DIR}/terminal_bridge_evidence.tsv" \
    --paf ONT "${SCRATCH}/ont.paf" \
    --paf HiFi "${SCRATCH}/hifi.paf" \
    --paf ONT_ALL "${SCRATCH}/ont_all_windows.paf"

  echo "[$(date '+%F %T')] Streaming selected candidate reads in parallel..."
  : > "${SCRATCH}/ONT_ALL.selected.fq"
  : > "${SCRATCH}/ONT.selected.fq"
  : > "${SCRATCH}/HiFi.selected.fq"
  JOBS=()
  if [[ -s "${GAP_DIR}/gap_bridge_evidence.tsv.ONT_ALL.ids" ]]; then
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_ont_all.fq.gz" | "${SEQKIT}" grep -j 4 -f "${GAP_DIR}/gap_bridge_evidence.tsv.ONT_ALL.ids" > "${SCRATCH}/ONT_ALL.selected.fq") &
    JOBS+=("$!")
  fi
  if [[ -s "${GAP_DIR}/gap_bridge_evidence.tsv.ONT.ids" ]]; then
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_ont_ge30k.fq.gz" | "${SEQKIT}" grep -j 4 -f "${GAP_DIR}/gap_bridge_evidence.tsv.ONT.ids" > "${SCRATCH}/ONT.selected.fq") &
    JOBS+=("$!")
  fi
  if [[ -s "${GAP_DIR}/gap_bridge_evidence.tsv.HiFi.ids" ]]; then
    if grep -Fxf "${BLOCKLIST}" "${GAP_DIR}/gap_bridge_evidence.tsv.HiFi.ids" >/dev/null; then
      echo "ERROR: Blocked HiFi read ID detected in PAF" >&2; exit 1
    fi
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_hifi_all.fq.gz" | "${SEQKIT}" grep -j 4 -f "${GAP_DIR}/gap_bridge_evidence.tsv.HiFi.ids" > "${SCRATCH}/HiFi.selected.fq") &
    JOBS+=("$!")
  fi
  for pid in "${JOBS[@]}"; do wait "${pid}"; done

  DONORS=(
    --donor-fasta "${ORG_DIR}/hap1.filtered.fa"
    --donor-fasta "${ORG_DIR}/hap2.filtered.fa"
  )

  echo "[$(date '+%F %T')] Executing 5-Tier Precision Closure (GFA overlap + MAPQ=0 p_utg DFS + hap donor + abpoa + terminal chains)..."
  "${PY}" "${PORT}/stage4_local_gapfill.py" fill \
    "${REF}" "${GAP_DIR}/gap_bridge_evidence.tsv" \
    "${GAP_DIR}/primary.gapfilled.fa.partial" "${GAP_DIR}/gapfill_audit.tsv" \
    --terminal-evidence "${GAP_DIR}/terminal_bridge_evidence.tsv" \
    --terminal-audit "${GAP_DIR}/terminal_bridge_audit.tsv" \
    "${DONORS[@]}" \
    --donor-min-identity 0.995 --donor-min-flank 40000 --donor-max-patch 500000 \
    --reads ONT_ALL "${SCRATCH}/ONT_ALL.selected.fq" \
    --reads ONT "${SCRATCH}/ONT.selected.fq" \
    --reads HiFi "${SCRATCH}/HiFi.selected.fq" \
    --abpoa "${ABPOA}" \
    --agp "${AGP}" \
    --contig-gfa "${ORG_DIR}/primary.filtered.gfa" \
    --utg-gfa "${ORG_DIR}/p_utg.filtered.gfa" \
    --utg-fasta "${ORG_DIR}/p_utg.filtered.fa" \
    --minimap2 "${MINIMAP2}" \
    --threads "${THREADS}"
  mv "${GAP_DIR}/primary.gapfilled.fa.partial" "${GAP_DIR}/primary.gapfilled.fa"
  "${SAMTOOLS}" faidx "${GAP_DIR}/primary.gapfilled.fa"
  touch "${GAP_DIR}/gapfill_sequence.done"
  fi

  A=$GAP_DIR/accel
  BAM=$GAP_DIR/hifi.gapfilled.bam
  FILLED=$GAP_DIR/primary.gapfilled.fa
  VERIFIED=$GAP_DIR/primary.verified.fa
  ONT=$GAP_DIR/m85
  export PATH=$T2T_BIN:$PATH PYTHONPATH=$PORT PYTHONDONTWRITEBYTECODE=1
  mkdir -p "$ONT"
  exec 9>>"$ONT/verify.lock"
  flock -n 9
  map_hifi_to_gapfilled() {
    local round=$1 target=$2
    if [[ ! -f $BAM.done || $(cat "$BAM.done") != "$round" ]]; then
      nice -n 5 bash "$BASE/scripts/hifi_merge.sh" "$round"
      test -f "$A/$round/bam.done"
      "$SAMTOOLS" quickcheck "$A/$round/merged.bam"
      "$PY" -c 'from competitive_ont import check_bam;import sys;check_bam(*sys.argv[1:])' "$target" "$A/$round/merged.bam"
      # Keep the round-one pair in accel/round1, publish only a checked alignment.
      ln -f "$A/$round/merged.bam" "$BAM.tmp"
      ln -f "$A/$round/merged.bam.csi" "$BAM.csi.tmp"
      mv -f "$BAM.tmp" "$BAM"
      mv -f "$BAM.csi.tmp" "$BAM.csi"
      echo "$round" >"$BAM.done.tmp"
      mv -f "$BAM.done.tmp" "$BAM.done"
    fi
    test -s "$BAM.csi"
    "$SAMTOOLS" quickcheck "$BAM"
    "$PY" -c 'from competitive_ont import check_bam;import sys;check_bam(*sys.argv[1:])' "$target" "$BAM"
  }
  if [[ ! -f $ONT/applied ]]; then
    map_hifi_to_gapfilled round1 "$FILLED"
    for suffix in '' .csi .done; do
      old=$GAP_DIR/hifi.gapfilled.round1.bam$suffix
      if [[ ! -e $old ]]; then ln "$BAM$suffix" "$old"; fi
    done
    echo "$(date) Stage 04d: checking HiFi windows and competitive ONT evidence"
    if [[ ! -s $ONT/competitive.paf ]]; then
      if tmux has-session -t =zav_m85gather 2>/dev/null; then
        while tmux has-session -t =zav_m85gather 2>/dev/null; do sleep 10; done
      else
        (cd "$ONT" && nice -n 5 bash "$BASE/scripts/m85_prepare.sh")
      fi
    fi
    test -s "$ONT/competitive.paf"
    tmp=$ONT/verified.$$.fa
    "$PY" "$PORT/stage4_local_gapfill.py" verify-patches "$REF" "$FILLED" \
      "$GAP_DIR/gapfill_audit.tsv" "$GAP_DIR/terminal_bridge_audit.tsv" \
      "$BAM" "$tmp" "$GAP_DIR/patch_depth_audit.tsv" \
      --hifi-bins "$GAP_DIR/patch_depth_audit.hifi_only.tsv" --ont-dir "$ONT"
    test -s "$GAP_DIR/verify_patches_hphase_audit.tsv"
    target=$FILLED
    if [[ -s $tmp ]]; then
      "$SAMTOOLS" faidx "$tmp"
      target=$tmp
    fi
    "$PY" -c 'from competitive_ont import check_assembly, Path;import sys;check_assembly(Path(sys.argv[1]), *sys.argv[2:])' "$GAP_DIR" "$target" "$REF"
    if [[ $target == "$tmp" ]]; then
      mv -f "$tmp" "$VERIFIED"
      mv -f "$tmp.fai" "$VERIFIED.fai"
    else
      test ! -e "$VERIFIED"
    fi
    touch "$ONT/applied"
  fi
  if [[ -s $VERIFIED ]]; then
    # Rollback changes the global competitor set and the k15 frequency threshold.
    # Re-map every whole query, including previously unmapped and split reads.
    echo "$(date) Competitive ONT verification complete. Starting verified-reference remap."
    R=$A/round2
    mkdir -p "$R" "$BASE/05_polish"
    if [[ ! -f $R/remap ]]; then
      ln -f "$VERIFIED" "$R/ref.fa"
      ln -f "$VERIFIED.fai" "$R/ref.fa.fai"
      nice -n 5 "$MERYL" count k=15 threads=32 memory=48g output "$R/k15.meryl" "$VERIFIED"
      "$MERYL" print greater-than distinct=0.9998 "$R/k15.meryl" > "$R/repeat.txt"
      test -s "$R/repeat.txt"
      LC_ALL=C sort "$A"/round1/b?/order >"$R/remote.keys"
      LC_ALL=C comm -23 "$A/all.keys" "$R/remote.keys" >"$R/local.keys"
      touch "$R/remap"
    fi
    (cd "$R" && bash "$BASE/scripts/hifi_restart.sh" a)
    # Stage 05 reuses the tables via the same lock, retrying any incomplete QV.
    nice -n 10 bash "$BASE/scripts/yak_pair.sh" before_verified "$VERIFIED" 6 9>&- >"$LOG_DIR/04d_yak_before.log" 2>&1 &
    qv=$!
    map_hifi_to_gapfilled round2 "$VERIFIED"
    wait "$qv" || echo "$(date) before_verified QV incomplete, Stage 05 will retry" >&2
  else
    map_hifi_to_gapfilled round1 "$FILLED"
  fi
  touch "$GAP_DIR/gapfill_verified.done"
fi
echo "$(date) Stage 04 HiFi + competitive ONT verification and BAM checks completed."
