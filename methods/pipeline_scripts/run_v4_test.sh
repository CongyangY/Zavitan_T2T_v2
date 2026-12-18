#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
DATA_DIR="${BASE}/01_data"
ORG_DIR="${BASE}/02_organelle_filter"
SCAF_DIR="${BASE}/03_scaffold/primary"
CACHE="${BASE}/04_gapclose/_paf_cache"
OUT_DIR="${BASE}/04_gapclose_v4_test"
PORT="${BASE}/scripts/hphase_port"
T2T_BIN="${BASE}/00_env/t2t_tools/bin"

PY="${T2T_BIN}/python3"
MINIMAP2="${T2T_BIN}/minimap2"
SAMTOOLS="${T2T_BIN}/samtools"
SEQKIT="${T2T_BIN}/seqkit"
ABPOA="${T2T_BIN}/abpoa"
IGZIP="${T2T_BIN}/igzip"
THREADS=32
export OMP_NUM_THREADS="${THREADS}"

REF="${SCAF_DIR}/primary.scaffolded.fa"
AGP="${SCAF_DIR}/primary.scaffolded.agp"
BLOCKLIST="${DATA_DIR}/pacbio_adapter_blocklist.txt"

mkdir -p "${OUT_DIR}/_scratch"
export TMPDIR="${OUT_DIR}/_scratch"

if [[ ! -s "${OUT_DIR}/gap_bridge_evidence.tsv" ]]; then
  echo "[$(date '+%F %T')] [v4-test] Step 1/4: Running fast pre-screened SUNk-guarded collect over cached 212 GB PAFs..."
  "${PY}" -u "${PORT}/stage4_local_gapfill_v4.py" collect \
    "${REF}" "${CACHE}/scaffold.sunk.bed" "${OUT_DIR}/gap_bridge_evidence.tsv" \
    --split-reads --min-reads 1 --max-patch 150000 \
    --terminal-evidence "${OUT_DIR}/terminal_bridge_evidence.tsv" \
    --paf ONT "${CACHE}/ont.paf" \
    --paf HiFi "${CACHE}/hifi.paf" \
    --paf ONT_ALL "${CACHE}/ont_all_windows.paf"
fi

wc -l "${OUT_DIR}/gap_bridge_evidence.tsv"* "${OUT_DIR}/terminal_bridge_evidence.tsv" || true

if [[ ! -s "${OUT_DIR}/_scratch/HiFi.selected.fq" || ! -s "${OUT_DIR}/_scratch/ONT.selected.fq" || ! -s "${OUT_DIR}/_scratch/ONT_ALL.selected.fq" ]]; then
  echo "[$(date '+%F %T')] [v4-test] Step 2/4: Extracting selected ONT_ALL, ONT, and clean HiFi candidate reads in parallel..."
  : > "${OUT_DIR}/_scratch/ONT_ALL.selected.fq"
  : > "${OUT_DIR}/_scratch/ONT.selected.fq"
  : > "${OUT_DIR}/_scratch/HiFi.selected.fq"
  JOBS=()
  if [[ -s "${OUT_DIR}/gap_bridge_evidence.tsv.ONT_ALL.ids" ]]; then
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_ont_all.fq.gz" | "${SEQKIT}" grep -j 4 -f "${OUT_DIR}/gap_bridge_evidence.tsv.ONT_ALL.ids" > "${OUT_DIR}/_scratch/ONT_ALL.selected.fq") &
    JOBS+=("$!")
  fi
  if [[ -s "${OUT_DIR}/gap_bridge_evidence.tsv.ONT.ids" ]]; then
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_ont_ge30k.fq.gz" | "${SEQKIT}" grep -j 4 -f "${OUT_DIR}/gap_bridge_evidence.tsv.ONT.ids" > "${OUT_DIR}/_scratch/ONT.selected.fq") &
    JOBS+=("$!")
  fi
  if [[ -s "${OUT_DIR}/gap_bridge_evidence.tsv.HiFi.ids" ]]; then
    if grep -Fxf "${BLOCKLIST}" "${OUT_DIR}/gap_bridge_evidence.tsv.HiFi.ids" >/dev/null; then
      echo "ERROR: Blocked HiFi read ID detected in PAF" >&2; exit 1
    fi
    ("${IGZIP}" -dc "${DATA_DIR}/zavitan_hifi_all.fq.gz" | "${SEQKIT}" grep -j 4 -f "${OUT_DIR}/gap_bridge_evidence.tsv.HiFi.ids" > "${OUT_DIR}/_scratch/HiFi.selected.fq") &
    JOBS+=("$!")
  fi
  for pid in "${JOBS[@]}"; do wait "${pid}"; done
fi

rm -rf "${OUT_DIR}"/tmp* "${OUT_DIR}/primary.gapfilled.fa.partial"

echo "[$(date '+%F %T')] [v4-test] Step 3/4: Running Stage 04 v4 5-Tier Precision Fill with SUNk single-copy preservation..."
"${PY}" -u "${PORT}/stage4_local_gapfill_v4.py" fill \
  "${REF}" "${OUT_DIR}/gap_bridge_evidence.tsv" \
  "${OUT_DIR}/primary.gapfilled.fa.partial" "${OUT_DIR}/gapfill_audit.tsv" \
  --terminal-evidence "${OUT_DIR}/terminal_bridge_evidence.tsv" \
  --terminal-audit "${OUT_DIR}/terminal_bridge_audit.tsv" \
  --sunk "${CACHE}/scaffold.sunk.bed" \
  --donor-fasta "${ORG_DIR}/hap1.filtered.fa" \
  --donor-fasta "${ORG_DIR}/hap2.filtered.fa" \
  --donor-min-identity 0.990 --donor-min-flank 10000 --donor-max-patch 500000 \
  --reads ONT_ALL "${OUT_DIR}/_scratch/ONT_ALL.selected.fq" \
  --reads ONT "${OUT_DIR}/_scratch/ONT.selected.fq" \
  --reads HiFi "${OUT_DIR}/_scratch/HiFi.selected.fq" \
  --abpoa "${ABPOA}" \
  --agp "${AGP}" \
  --contig-gfa "${ORG_DIR}/primary.filtered.gfa" \
  --utg-gfa "${ORG_DIR}/p_utg.filtered.gfa" \
  --utg-fasta "${ORG_DIR}/p_utg.filtered.fa" \
  --minimap2 "${MINIMAP2}" \
  --threads "${THREADS}"

mv -f "${OUT_DIR}/primary.gapfilled.fa.partial" "${OUT_DIR}/primary.gapfilled.fa"
"${SAMTOOLS}" faidx "${OUT_DIR}/primary.gapfilled.fa"

echo "[$(date '+%F %T')] [v4-test] Step 4/4: Auditing 14 chromosomes (WEW_new vs v3 vs v4)..."
"${PY}" -u - << 'PY' | tee "${OUT_DIR}/v4_vs_v3_vs_wew_summary.txt"
import sys
from collections import Counter
sys.path.insert(0, '/srv/zavitan/work/scripts/hphase_port')
from rye_stage_io import Fasta, read_table
from stage4_local_gapfill_v4 import n_runs, terminal_telomere_caps

BASE = '/srv/zavitan/work'
wew = Fasta('/srv/zavitan/T-car/data/raw/zavitan_wew/WEW_new.chr.fa')
v3 = Fasta(f'{BASE}/04_gapclose/primary.gapfilled.fa')
v4 = Fasta(f'{BASE}/04_gapclose_v4_test/primary.gapfilled.fa')
caps = terminal_telomere_caps(v4, scan_bp=15000)

chrs = [f'chr{i}{s}' for i in range(1, 8) for s in ('A', 'B')]
print('\n=== 14-CHROMOSOME GAP & TELOMERE BENCHMARK: WEW_new (NG 2026) vs v3 vs v4 ===')
print(f'{"Chrom":<7} {"WEW_gaps":>8} {"v3_gaps":>8} {"v4_gaps":>8} {"v4_len_bp":>14} {"5p_Telo":>8} {"3p_Telo":>8} {"Status":<18}')
tot_wew = tot_v3 = tot_v4 = t2t_0gap = near_1gap = telo_ends = 0
for c in chrs:
    gw = len(list(n_runs(wew, c)))
    g3 = len(list(n_runs(v3, c)))
    g4 = len(list(n_runs(v4, c)))
    l4 = v4.records[c][0]
    tL = caps[c, 'left']
    tR = caps[c, 'right']
    tot_wew += gw; tot_v3 += g3; tot_v4 += g4
    telo_ends += int(tL) + int(tR)
    if g4 == 0:
        t2t_0gap += 1
        st = '0-Gap T2T (2 telo)' if (tL and tR) else '0-Gap (1 telo)'
    elif g4 == 1:
        near_1gap += 1
        st = '1-Gap near-T2T'
    else:
        st = f'{g4}-Gaps'
    print(f'{c:<7} {gw:>8} {g3:>8} {g4:>8} {l4:>14,} {"YES" if tL else "NO":>8} {"YES" if tR else "NO":>8} {st:<18}')
print('-' * 85)
print(f'TOTAL   {tot_wew:>8} {tot_v3:>8} {tot_v4:>8}   | 0-Gap chrs={t2t_0gap}/14 | <=1-Gap chrs={t2t_0gap+near_1gap}/14 | Telomeres={telo_ends}/28')

st_cnt = Counter()
closed_cnt = 0
for row in read_table(f'{BASE}/04_gapclose_v4_test/gapfill_audit.tsv'):
    st_cnt[row['status']] += 1
    if row['patch_bp'] != '':
        closed_cnt += 1
print(f'\n=== INTERNAL GAP AUDIT BREAKDOWN (closed={closed_cnt}/360) ===')
for k, v in st_cnt.most_common():
    print(f'  {k}: {v}')

print('\n=== TERMINAL BRIDGE AUDIT ===')
for row in read_table(f'{BASE}/04_gapclose_v4_test/terminal_bridge_audit.tsv'):
    print(' ', dict(row))
PY

touch "${OUT_DIR}/v4_test.done"
echo "[$(date '+%F %T')] [v4-test] ALL DONE."
