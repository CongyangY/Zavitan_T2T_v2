#!/usr/bin/env bash
set -euo pipefail

BASE="/srv/zavitan/work"
POL_DIR="${BASE}/05_polish"
REP_DIR="${BASE}/07_repeat_cent_telo"
GENE_DIR="${BASE}/08_gene_tcar"
LOG_DIR="${BASE}/logs"
T2T_ENV="${BASE}/00_env/t2t_tools"
TCAR_DIR="/srv/zavitan/T-car"
TCAR_PY="${T2T_ENV}/bin/python3"
MINIPROT="${T2T_ENV}/bin/miniprot"
mkdir -p "${REP_DIR}" "${GENE_DIR}" "${LOG_DIR}"

FINAL_CHR="${POL_DIR}/Zavitan_T2T_v2.chr.fa"
export PYTHONDONTWRITEBYTECODE=1 PATH="$T2T_ENV/bin:$PATH"
cd "$GENE_DIR"
exec 9>>stage6.lock
flock 9
[[ ! -f tcar_dual_fusion.done ]] || exit 0
test -f "$POL_DIR/polish.done"
test -s "$FINAL_CHR"
echo "Stage 06 skips TRASH. Stage 05 handles CENH3."
free=$(( $(nproc) - $(cut -d. -f1 /proc/loadavg) ))
((free>80)) && free=80
((free<8)) && free=8
if [[ ! -f "$REP_DIR/hite.done" ]]; then
 mkdir -p "$REP_DIR/HiTE_out"
 nice -n 10 bash "$BASE/scripts/stage6_repeat.sh" "$REP_DIR/HiTE_out" "$FINAL_CHR" > "$LOG_DIR/06a_hite.log" 2>&1 &
 rm_pid=$!
fi
PROT_DB="$TCAR_DIR/data/raw/m3_cross_clade/wew_4x/external.faa"
if [[ ! -f miniprot_hints.done ]]; then
 nice -n 10 "$MINIPROT" -t "$((free/3))" --gff "$FINAL_CHR" "$PROT_DB" >external_on_Zavitan_v2.miniprot.gff3.tmp 2>"$LOG_DIR/06d_miniprot.log"
 grep -q $'\tmRNA\t' external_on_Zavitan_v2.miniprot.gff3.tmp
 mv -f external_on_Zavitan_v2.miniprot.gff3.tmp external_on_Zavitan_v2.miniprot.gff3
 touch miniprot_hints.done
fi
if [[ -n ${rm_pid:-} ]]; then
  wait "$rm_pid"
  for ch in chr{1..7}{A,B}; do
    until [[ -f $REP_DIR/HiTE_out/shards/$ch/done ]]; do sleep 30; done
  done
  "$TCAR_PY" "$BASE/scripts/stage6_merge.py" "$REP_DIR/HiTE_out" "$FINAL_CHR.fai"
  touch "$REP_DIR/hite.done"
fi
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4

DIAMOND=$HOME/sofw/mambaforge-pypy3/envs/busco/bin/diamond
if [[ ! -s external.dmnd ]]; then "$DIAMOND" makedb --in "$PROT_DB" -d external -p 12; fi
run_tcar_track() {
  local track_name="$1"
  local backbone_gff="$2"
  local te_gff="$3"
  local out_sub="${GENE_DIR}/tcar_v062_${track_name}"
  mkdir -p "${out_sub}"

  if [[ -f "${out_sub}/track.done" ]]; then
    return 0
  fi

  echo "[$(date '+%F %T')] Running T-CAR v0.6.2 (${track_name}): 2-fold neural reconcile + A<->B coupling..."
  PYTHONPATH="${TCAR_DIR}/src" "${TCAR_PY}" -m tcar.cli audit \
    --gff "${backbone_gff}" \
    --te "${te_gff}" \
    --out-prefix "${out_sub}/pre_tcar_audit" \
    > "${LOG_DIR}/06e_${track_name}_pre_audit.log" 2>&1

  local SET1="chr1A,chr1B,chr2A,chr2B,chr3A,chr3B"
  local SET2="chr4A,chr4B,chr5A,chr5B,chr6A,chr6B,chr7A,chr7B"

  local nthreads parallel
  project_sisters() {
    local proj=$1 query=$2 ch sub target
    local -a chroms selected
    mkdir -p "$proj"
    [[ ! -f $proj/done ]] || return 0
  PYTHONPATH="${TCAR_DIR}/src" "${TCAR_PY}" - "${FINAL_CHR}" "${out_sub}/reconciled_14chr.gff3" "$proj" "$query" <<'PY'
import sys
from pathlib import Path
from tcar.fasta_index import IndexedFasta, inspect_orf, translate_cds
from tcar.gff_io import load_gene_models

fa_path, gff_path, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
genome = IndexedFasta(fa_path)
models = load_gene_models(gff_path, chrom_filter=set(sys.argv[4].split(",")))
with open(out_dir / "donors_A.faa", "w") as fa_a, open(out_dir / "donors_B.faa", "w") as fa_b:
    for g in models:
        cds = genome.spliced_cds(g.canonical)
        if not inspect_orf(cds).valid:
            continue
        pep = translate_cds(cds).rstrip("*")
        if not 30 <= len(pep) <= 8192 or "*" in pep:
            continue
        if g.chrom.endswith("A"):
            fa_a.write(f">{g.gene_id}\n{pep}\n")
        elif g.chrom.endswith("B"):
            fa_b.write(f">{g.gene_id}\n{pep}\n")
PY

    IFS=, read -r -a chroms <<<"$query"
    for sub in A B; do
      if [[ $sub == A ]]; then target=B; else target=A; fi
      selected=()
      for ch in "${chroms[@]}"; do
        if [[ $ch == *"$target" ]]; then selected+=("$ch"); fi
      done
      test -s "$proj/donors_$sub.faa"
      samtools faidx "$FINAL_CHR" "${selected[@]}" >"$proj/target.fa"
      nice -n 10 "$MINIPROT" -t "$nthreads" --gff "$proj/target.fa" "$proj/donors_$sub.faa" \
        >"$proj/${sub}_on_$target.miniprot.gff3" 2>"$proj/${sub}_on_$target.log"
      grep -q '^##PAF' "$proj/${sub}_on_$target.miniprot.gff3"
    done
    rm -f "$proj/target.fa"
    touch "$proj/done"
  }
  run_fold() {
    local mode=$1 number=$2 train=$3 query=$4 stem=$5
    local -a options
    case "$mode" in
      reconcile)
        options=(--braker "$backbone_gff" --protein-hints "$GENE_DIR/external_on_Zavitan_v2.miniprot.gff3" --clade monocot --neural)
        ;;
      couple)
        local proj=$out_sub/$stem.projections
        project_sisters "$proj" "$query"
        options=(--gff "$out_sub/reconciled_14chr.gff3"
           --projections "$proj/A_on_B.miniprot.gff3" "$proj/B_on_A.miniprot.gff3"
           --donors "$proj/donors_A.faa" "$proj/donors_B.faa"
           --miniprot "$MINIPROT" --threads "$nthreads")
        ;;
    esac
    local dest=$out_sub/$stem
    if [[ ! -f $dest.done ]]; then
      nice -n 10 "$TCAR_PY" -m tcar.cli "$mode" --fasta "$FINAL_CHR" --te "$te_gff" \
        --train-chroms "$train" --chroms "$query" "${options[@]}" \
        --out-gff "$dest.gff3" --audit-tsv "$dest.audit.tsv" \
        >"$LOG_DIR/06_${track_name}_${mode}_f$number.log" 2>&1
      test -s "$dest.audit.tsv"
      grep -q $'\tCDS\t' "$dest.gff3"
      touch "$dest.done"
    fi
  }
  folds() {
    local mode=$1 prefix=$2 first second rc=0
    # nproc honors the per-process OpenMP cap. Count the host allocation here only.
    local idle=$(( $(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc) - $(cut -d. -f1 /proc/loadavg) ))
    parallel=1
    if (( idle >= 20 && $(awk '/MemAvailable/{print $2}' /proc/meminfo) > 419430400 )); then parallel=2; fi
    nthreads=$((idle/parallel))
    ((nthreads<4)) && nthreads=4
    ((nthreads>32)) && nthreads=32
    echo "$(date) $track_name $mode parallel folds=$parallel threads=$nthreads"
    run_fold "$mode" 1 "$SET1" "$SET2" "${prefix}_set2" &
    first=$!
    if (( parallel == 1 )); then wait "$first"; fi
    run_fold "$mode" 2 "$SET2" "$SET1" "${prefix}_set1" &
    second=$!
    if (( parallel == 2 )); then wait "$first" || rc=1; fi
    wait "$second" || rc=1
    return "$rc"
  }
  folds reconcile reconcile
  cat "${out_sub}/reconcile_set1.gff3" <(grep -v '^#' "${out_sub}/reconcile_set2.gff3") \
    > "${out_sub}/reconciled_14chr.gff3"

  folds couple coupled
  cat "${out_sub}/coupled_set1.gff3" <(grep -v '^#' "${out_sub}/coupled_set2.gff3") \
    > "${out_sub}/coupled_14chr.gff3"
  "$TCAR_PY" - "$FINAL_CHR" "$out_sub" <<'PYQ'
from tcar.fasta_index import IndexedFasta, translate_cds, inspect_orf
from tcar.gff_io import load_gene_models
import sys
genome=IndexedFasta(sys.argv[1])
with open(sys.argv[2]+"/query.fa","w") as out:
    for g in load_gene_models(sys.argv[2]+"/coupled_14chr.gff3"):
        cds=genome.spliced_cds(g.canonical)
        if not inspect_orf(cds).valid: continue
        pep=translate_cds(cds)
        if 30 <= len(pep) <= 8192 and "*" not in pep:
            print(">"+g.gene_id,pep,sep=chr(10),file=out)
PYQ
  "$DIAMOND" blastp -q "$out_sub/query.fa" -d external -p 24 --id 50 --query-cover 70 --subject-cover 70 -e 1e-10 -k 1 -f 6 qseqid sseqid pident length evalue >"$out_sub/hits.tsv"
  awk 'BEGIN{print "gene_id\thomology_supported"}{print $1"\tTrue"}' "$out_sub/hits.tsv" >"$out_sub/hom.tsv"
  "$TCAR_PY" -m tcar.cli qc --fasta "$FINAL_CHR" --gff "$out_sub/coupled_14chr.gff3" --te "$te_gff" --homology-tsv "$out_sub/hom.tsv" --out-prefix "$out_sub/graded"
  test -s "$out_sub/graded.qc.gff3"
  touch "${out_sub}/track.done"
}

# ==============================================================================
# 3. Execute Both T-CAR v0.6.2 Coupled Tracks + Non-Redundant Master Consensus Fusion
# ==============================================================================
if [[ ! -f "${GENE_DIR}/tcar_dual_fusion.done" ]]; then
  EVIANN_GFF="$GENE_DIR/eviann/genome.fa.pseudo_label.gff"
  HELIXER_GFF="$GENE_DIR/helixer_raw/Zavitan_v2.helixer_14chr.gff3"
  TE_GFF="$REP_DIR/HiTE_out/HiTE.out"
  export PYTHONPATH="$TCAR_DIR/src"
  # Start the first available backbone as soon as the two common inputs are complete.
  while [[ ! -f tcar_v062_Helixer/track.done || ! -f tcar_v062_EviAnn/track.done ]]; do
    if [[ -f helixer_gpu51.done && ! -f tcar_v062_Helixer/track.done ]]; then
      run_tcar_track "Helixer" "$HELIXER_GFF" "$TE_GFF"
    elif [[ -f eviann.done && ! -f tcar_v062_EviAnn/track.done ]]; then
      run_tcar_track "EviAnn" "$EVIANN_GFF" "$TE_GFF"
    else
      sleep 30
    fi
  done

  cp "${GENE_DIR}/tcar_v062_EviAnn/graded.qc.gff3" "${GENE_DIR}/TdZav_T2T_v2.EviAnn_TCAR.gff3"
  cp "${GENE_DIR}/tcar_v062_Helixer/graded.qc.gff3" "${GENE_DIR}/TdZav_T2T_v2.Helixer_TCAR.gff3"

  echo "[$(date '+%F %T')] Fusing EviAnn+T-CAR & Helixer+T-CAR tracks and formatting TdZav.v2.<Chr>G<000100>..."
  PYTHONPATH="${TCAR_DIR}/src" "${TCAR_PY}" - \
    "${FINAL_CHR}" \
    "${GENE_DIR}/TdZav_T2T_v2.EviAnn_TCAR.gff3" \
    "${GENE_DIR}/TdZav_T2T_v2.Helixer_TCAR.gff3" \
    "${GENE_DIR}/TdZav_T2T_v2.HC" <<'PY'
import sys
from pathlib import Path
from tcar.fasta_index import IndexedFasta, inspect_orf, translate_cds
from tcar.gff_io import load_gene_models

fa_path = Path(sys.argv[1])
eviann_gff = Path(sys.argv[2])
helixer_gff = Path(sys.argv[3])
out_pref = Path(sys.argv[4])

genome = IndexedFasta(fa_path)
ev_models = load_gene_models(eviann_gff)
hx_models = load_gene_models(helixer_gff)

# Index CDS intervals per chromosome from EviAnn+T-CAR primary evidence track
ev_cds_by_chr = {}
merged = []
for g in ev_models:
    cds_seq = genome.spliced_cds(g.canonical)
    if g.canonical.attrs.get("tcar_tier") not in ("A","B") or not inspect_orf(cds_seq).valid or len(cds_seq) < 90:
        continue
    merged.append(("EviAnn+TCAR_v0.6.2", g))
    for s, e in g.canonical.cds:
        ev_cds_by_chr.setdefault(g.chrom, []).append((s, e))

for ch, ivs in list(ev_cds_by_chr.items()):
    ivs.sort()
    m_ivs = []
    for s, e in ivs:
        if not m_ivs or s > m_ivs[-1][1]:
            m_ivs.append([s, e])
        else:
            m_ivs[-1][1] = max(m_ivs[-1][1], e)
    ev_cds_by_chr[ch] = [(x[0], x[1]) for x in m_ivs]

starts_by_chr = {ch:[x[0] for x in ivs] for ch,ivs in ev_cds_by_chr.items()}
def overlaps_any_cds(chrom: str, cds_list: list[tuple[int, int]]) -> bool:
    existing = ev_cds_by_chr.get(chrom, [])
    if not existing:
        return False
    import bisect
    starts = starts_by_chr[chrom]
    for s, e in cds_list:
        idx = bisect.bisect_right(starts, e)
        if idx > 0 and existing[idx - 1][1] >= s:
            return True
    return False

rescued_hx = 0
for g in hx_models:
    cds_seq = genome.spliced_cds(g.canonical)
    if g.canonical.attrs.get("tcar_tier") not in ("A","B") or not inspect_orf(cds_seq).valid or len(cds_seq) < 150:
        continue
    if not overlaps_any_cds(g.chrom, list(g.canonical.cds)):
        merged.append(("Helixer+TCAR_v0.6.2", g))
        rescued_hx += 1

chr_order = {f"chr{g}{s}": i for i, (g, s) in enumerate((g, s) for g in range(1, 8) for s in ("A", "B"))}
merged.sort(key=lambda item: (chr_order.get(item[1].chrom, 99), item[1].start, item[1].end))

assert rescued_hx < len(merged), "No eligible EviAnn models"
counters = {}
with open(str(out_pref) + ".gff3", "w") as gff_f, \
     open(str(out_pref) + ".cds.fa", "w") as cds_f, \
     open(str(out_pref) + ".pep.fa", "w") as pep_f, \
     open(str(out_pref) + ".fusion_summary.tsv", "w") as sum_f:
    gff_f.write("##gff-version 3\n")
    sum_f.write("gene_id\tchrom\tstart\tend\tstrand\ttrack_source\torig_gene_id\tpep_len\n")
    for track_src, g in merged:
        sc = g.chrom.replace("chr", "")
        idx = counters.get(sc, 0) + 100
        counters[sc] = idx
        gid = f"TdZav.v2.{sc}G{idx:06d}"
        tid = f"{gid}.1"
        tx = g.canonical
        cds = genome.spliced_cds(tx)
        pep = translate_cds(cds).rstrip("*")

        gff_f.write(f"{g.chrom}\t{track_src}\tgene\t{g.start}\t{g.end}\t.\t{g.strand}\t.\tID={gid};orig_id={g.gene_id};track={track_src};tcar_tier={tx.attrs['tcar_tier']}\n")
        gff_f.write(f"{g.chrom}\t{track_src}\tmRNA\t{tx.start}\t{tx.end}\t.\t{g.strand}\t.\tID={tid};Parent={gid};track={track_src};tcar_tier={tx.attrs['tcar_tier']}\n")
        exons = tx.exons if tx.exons else tx.cds
        for ei, (es, ee) in enumerate(sorted(exons, reverse=(g.strand == "-")), 1):
            gff_f.write(f"{g.chrom}\t{track_src}\texon\t{es}\t{ee}\t.\t{g.strand}\t.\tID={tid}.exon{ei};Parent={tid}\n")
        rem = 0
        for ci, (cs, ce) in enumerate(sorted(tx.cds, reverse=(g.strand == "-")), 1):
            phase = (3 - rem) % 3
            gff_f.write(f"{g.chrom}\t{track_src}\tCDS\t{cs}\t{ce}\t.\t{g.strand}\t{phase}\tID={tid}.cds{ci};Parent={tid}\n")
            rem = (rem + (ce - cs + 1)) % 3

        cds_f.write(f">{tid} gene={gid} track={track_src} loc={g.chrom}:{g.start}-{g.end}({g.strand})\n{cds}\n")
        pep_f.write(f">{tid} gene={gid} track={track_src} loc={g.chrom}:{g.start}-{g.end}({g.strand})\n{pep}\n")
        sum_f.write(f"{gid}\t{g.chrom}\t{g.start}\t{g.end}\t{g.strand}\t{track_src}\t{g.gene_id}\t{len(pep)}\n")

print(f"Fused {len(merged)-rescued_hx:,} EviAnn+T-CAR loci + {rescued_hx:,} non-overlapping Helixer+T-CAR rescued loci = {len(merged):,} total HC genes.")
PY

  "$TCAR_PY" "$BASE/scripts/stage6_compleasm.py" > "$LOG_DIR/06h_compleasm_pep.log" 2>&1
  test -s compleasm_proteins/summary.txt
  touch tcar_dual_fusion.done
fi
