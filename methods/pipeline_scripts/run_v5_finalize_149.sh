#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
SCAF_DIR="${BASE}/03_scaffold/primary"
CACHE="${BASE}/04_gapclose/_paf_cache"
V4_DIR="${BASE}/04_gapclose_v4_test"
V5_DIR="${BASE}/04_gapclose_v5"
PORT="${BASE}/scripts/hphase_port"
T2T_BIN="${BASE}/00_env/t2t_tools/bin"

PY="${T2T_BIN}/python3"
MINIMAP2="${T2T_BIN}/minimap2"
SAMTOOLS="${T2T_BIN}/samtools"
ABPOA="${T2T_BIN}/abpoa"
THREADS=32
export OMP_NUM_THREADS="${THREADS}"

REF="${SCAF_DIR}/primary.scaffolded.fa"
ORG_REF="${BASE}/03_scaffold/refs/wheat_organelle_refs.fa"

rm -f "${V5_DIR}/_rutg.tmp.fa" "${V5_DIR}/_rutg.tmp.fa.fai"

echo "[$(date '+%F %T')] [v5-finalize] Integrating Tier 5a..5d closures and emitting 04_gapclose_v5/primary.gapfilled.fa..."
"${PY}" -u "${PORT}/stage4_v5_deep_gapclose.py" finalize \
  --original "${REF}" \
  --sunk "${CACHE}/scaffold.sunk.bed" \
  --v4-term-evidence "${V4_DIR}/terminal_bridge_evidence.tsv" \
  --v4-hifi-fq "${V4_DIR}/_scratch/HiFi.selected.fq" \
  --v4-ont-fq "${V4_DIR}/_scratch/ONT.selected.fq" \
  --v4-ont-all-fq "${V4_DIR}/_scratch/ONT_ALL.selected.fq" \
  --hifi-fq "${V5_DIR}/_scratch/HiFi.v5.fq" \
  --ont-fq "${V5_DIR}/_scratch/ONT.v5.fq" \
  --flye-tsv "${V5_DIR}/flye_bridges.tsv" \
  --flye-fa "${V5_DIR}/flye_bridges.fa" \
  --organelle-ref "${ORG_REF}" \
  --minimap2 "${MINIMAP2}" \
  --abpoa "${ABPOA}" \
  --threads "${THREADS}" \
  --out-dir "${V5_DIR}" \
  --out-fasta "${V5_DIR}/primary.gapfilled.fa" \
  --out-audit "${V5_DIR}/gapfill_audit.tsv" \
  --out-term-audit "${V5_DIR}/terminal_bridge_audit.tsv"

"${SAMTOOLS}" faidx "${V5_DIR}/primary.gapfilled.fa"

echo "[$(date '+%F %T')] [v5-finalize] Auditing 14 chromosomes (WEW_new vs v4 vs v5)..."
"${PY}" -u - << 'PY' | tee "${V5_DIR}/v5_vs_v4_vs_wew_summary.txt"
import sys
from collections import Counter
sys.path.insert(0, '/srv/zavitan/work/scripts/hphase_port')
from rye_stage_io import Fasta, read_table
from stage4_local_gapfill_v4 import n_runs, terminal_telomere_caps

BASE = '/srv/zavitan/work'
wew = Fasta('/srv/zavitan/T-car/data/raw/zavitan_wew/WEW_new.chr.fa')
v4 = Fasta(f'{BASE}/04_gapclose_v4_test/primary.gapfilled.fa')
v5 = Fasta(f'{BASE}/04_gapclose_v5/primary.gapfilled.fa')
caps = terminal_telomere_caps(v5, scan_bp=15000)

chrs = [f'chr{i}{s}' for i in range(1, 8) for s in ('A', 'B')]
print('\n=== 14-CHROMOSOME GAP & TELOMERE BENCHMARK: WEW_new (NG 2026) vs v4 vs v5 ===')
print(f'{"Chrom":<7} {"WEW_gaps":>8} {"v4_gaps":>8} {"v5_gaps":>8} {"v5_len_bp":>14} {"5p_Telo":>8} {"3p_Telo":>8} {"Status":<18}')
tot_wew = tot_v4 = tot_v5 = t2t_0gap = near_1gap = telo_ends = 0
for c in chrs:
    gw = len(list(n_runs(wew, c)))
    g4 = len(list(n_runs(v4, c)))
    g5 = len(list(n_runs(v5, c)))
    l5 = v5.records[c][0]
    tL = caps[c, 'left']
    tR = caps[c, 'right']
    tot_wew += gw; tot_v4 += g4; tot_v5 += g5
    telo_ends += int(tL) + int(tR)
    if g5 == 0:
        t2t_0gap += 1
        st = '0-Gap T2T (2 telo)' if (tL and tR) else '0-Gap (1 telo)'
    elif g5 == 1:
        near_1gap += 1
        st = '1-Gap near-T2T'
    else:
        st = f'{g5}-Gaps'
    print(f'{c:<7} {gw:>8} {g4:>8} {g5:>8} {l5:>14,} {"YES" if tL else "NO":>8} {"YES" if tR else "NO":>8} {st:<18}')
print('-' * 85)
print(f'TOTAL   {tot_wew:>8} {tot_v4:>8} {tot_v5:>8}   | 0-Gap chrs={t2t_0gap}/14 | <=1-Gap chrs={t2t_0gap+near_1gap}/14 | Telomeres={telo_ends}/28')

st_cnt = Counter()
closed_cnt = 0
for row in read_table(f'{BASE}/04_gapclose_v5/gapfill_audit.tsv'):
    st_cnt[row['status']] += 1
    if row['patch_bp'] != '':
        closed_cnt += 1
print(f'\n=== V5 INTERNAL GAP AUDIT BREAKDOWN (closed={closed_cnt}/360) ===')
for k, v in st_cnt.most_common():
    print(f'  {k}: {v}')

print('\n=== TERMINAL BRIDGE AUDIT ===')
for row in read_table(f'{BASE}/04_gapclose_v5/terminal_bridge_audit.tsv'):
    print(' ', dict(row))
PY

touch "${V5_DIR}/v5_finalize.done"
echo "[$(date '+%F %T')] [v5-finalize] ALL DONE."
