#!/usr/bin/env bash
set -euo pipefail
ulimit -n 65536 || true

BASE="/srv/zavitan/work"
DATA_DIR="${BASE}/01_data"
ASM_DIR="${BASE}/02_assembly"
ORG_DIR="${BASE}/02_organelle_filter"
SCAF_DIR="${BASE}/03_scaffold"
REFS="${SCAF_DIR}/refs"
LOG_DIR="${BASE}/logs"
PORT="${BASE}/scripts/hphase_port"
T2T_BIN="${BASE}/00_env/t2t_tools/bin"

PY="${T2T_BIN}/python3"
MINIMAP2="${T2T_BIN}/minimap2"
WINNOWMAP="${T2T_BIN}/winnowmap"
SAMTOOLS="${T2T_BIN}/samtools"
MERYL="${T2T_BIN}/meryl"
LOOKUP="${T2T_BIN}/meryl-lookup"
CHROMAP="/srv/zavitan/tools/sofw/mambaforge-pypy3/envs/chromap/bin/chromap"
BLASTN="/srv/zavitan/tools/sofw/ncbi-blast-2.15.0+/bin/blastn"
MAKEBLASTDB="/srv/zavitan/tools/sofw/ncbi-blast-2.15.0+/bin/makeblastdb"
YAHS="${BASE}/00_env/yahs-1.2.2/yahs"
JUICER="${BASE}/00_env/yahs-1.2.2/juicer"
JUICER_JAR="/srv/zavitan/tools/sofw/HapHiC/utils/juicer_tools.1.9.9_jcuda.0.8.jar"
JAVA="/usr/bin/java"
BOWTIE2="/usr/bin/bowtie2"
BOWTIE2_BUILD="/usr/bin/bowtie2-build"
THREADS=96
export OMP_NUM_THREADS="${THREADS}"

mkdir -p "${ORG_DIR}" "${SCAF_DIR}/primary" "${LOG_DIR}"

# ==============================================================================
# 1. Stage 2 Organelle Filtering (primary, hap1, hap2, p_utg)
# ==============================================================================
if [[ ! -f "${ORG_DIR}/organelle_filter.done" ]]; then
  echo "[$(date '+%F %T')] Running GFA-aware chloroplast/mitochondrion filtering..."
  LINEAGES=(primary hap1 hap2)
  GFAS=(
    "${ASM_DIR}/hifiasm_v025/primary.raw.gfa"
    "${ASM_DIR}/hifiasm_v025/hap1.raw.gfa"
    "${ASM_DIR}/hifiasm_v025/hap2.raw.gfa"
  )
  "${PY}" "${PORT}/stage2_organelle_filter.py" \
    --lineages "${LINEAGES[@]}" \
    --gfa "${GFAS[@]}" \
    --reference "${REFS}/wheat_organelle_refs.fa" \
    --minimap2 "${MINIMAP2}" \
    --threads "${THREADS}" \
    --inbred \
    --out "${ORG_DIR}"

  "${PY}" "${PORT}/stage3b_organelle.py" \
    "${ASM_DIR}/hifiasm_v025/p_utg.raw.gfa" \
    "${REFS}/wheat_organelle_refs.fa" \
    "${MINIMAP2}" \
    "${ORG_DIR}" \
    --threads "${THREADS}"

  touch "${ORG_DIR}/organelle_filter.done"
fi

# ==============================================================================
# 2. Build 100% Subgenome-Unique WEW_new SUNk Collinearity Markers (14 chromosomes)
# ==============================================================================
if [[ ! -f "${REFS}/wew_sunk_markers.done" ]]; then
  echo "[$(date '+%F %T')] Building subgenome-unique WEW_new SUNk collinearity markers across chr1A-chr7B..."
  WEW_REF="/srv/zavitan/T-car/data/raw/zavitan_wew/WEW_new.chr.fa"
  WORK_M="${SCAF_DIR}/_marker_scratch"
  rm -rf "${WORK_M}" && mkdir -p "${WORK_M}"
  "${MERYL}" count k=31 memory=72g threads="${THREADS}" output "${WORK_M}/ref.k31.meryl" "${WEW_REF}"
  "${MERYL}" equal-to 1 "${WORK_M}/ref.k31.meryl" output "${WORK_M}/ref.unique.meryl"
  "${LOOKUP}" -bed -sequence "${WEW_REF}" -output /dev/stdout -mers "${WORK_M}/ref.unique.meryl" \
    | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" merge-sunk > "${WORK_M}/ref.sunk.bed"
  "${PY}" - "${WEW_REF}" "${WORK_M}/ref.sunk.bed" "${REFS}/WEW_new.sunk_markers.tsv" "${REFS}/WEW_new.sunk_probes.fa" <<'PY'
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
# Sample one 500-bp single-copy SUNk interval every 200 kb across chr1A-chr7B
ref_path, bed_path, out_tsv, out_fa = sys.argv[1:5]
sys.path.insert(0, "/srv/zavitan/work/scripts/hphase_port")
from rye_stage_io import CHROMS, Fasta, write_fasta, write_table

fa = Fasta(ref_path)
chrom_set = set(CHROMS)
last_bin = {}
rows = []
with open(bed_path) as bed, open(out_fa, "w") as pf:
    for line in bed:
        c, s, e = line.split()[:3]
        if c not in chrom_set:
            continue
        s, e = int(s), int(e)
        if e - s < 500:
            continue
        b = s // 200_000
        if last_bin.get(c, -1) == b:
            continue
        mid = (s + e) // 2
        seq = fa.fetch(c, mid - 250, mid + 250)
        if not re.fullmatch(r"[ACGT]{500}", seq):
            continue
        last_bin[c] = b
        mid_mb = f"{mid / 1_000_000:.6f}"
        mid_id = f"WEWsunk_{c}_{mid}"
        rows.append((mid_id, c, mid_mb, "SUNk500"))
        write_fasta(pf, mid_id, (seq,))
write_table(out_tsv, ("marker_id", "chromosome", "cm", "platform_flank"), rows)
print(f"Generated {len(rows):,} subgenome-unique 500bp SUNk collinearity markers across 14 chromosomes.")
PY
  rm -rf "${WORK_M}"
  touch "${REFS}/wew_sunk_markers.done"
fi

# ==============================================================================
# 3. SUNk k=31 Rabl-Immune Hi-C Filtering + YaHS 1.2.2 + Native Juicebox .hic
# ==============================================================================
CONTIGS="${ORG_DIR}/primary.filtered.fa"
GRAPH="${ORG_DIR}/primary.filtered.gfa"
FOLDER="${SCAF_DIR}/primary"
PREF="${FOLDER}/primary"
SCRATCH="${FOLDER}/_scratch"
mkdir -p "${SCRATCH}" "${FOLDER}/04.build"
export TMPDIR="${SCRATCH}"

[[ -s "${CONTIGS}.fai" ]] || "${SAMTOOLS}" faidx "${CONTIGS}"

if [[ ! -s "${PREF}.sunk.bed" ]]; then
  echo "[$(date '+%F %T')] Computing single-copy k=31 SUNk BED on primary contigs..."
  rm -rf "${SCRATCH}/ctg.k31.meryl" "${SCRATCH}/ctg.unique.meryl"
  "${MERYL}" count k=31 threads="${THREADS}" memory=72g output "${SCRATCH}/ctg.k31.meryl" "${CONTIGS}"
  "${MERYL}" equal-to 1 "${SCRATCH}/ctg.k31.meryl" output "${SCRATCH}/ctg.unique.meryl"
  "${LOOKUP}" -bed -sequence "${CONTIGS}" -output /dev/stdout -mers "${SCRATCH}/ctg.unique.meryl" \
    | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" merge-sunk > "${PREF}.sunk.bed.partial"
  mv "${PREF}.sunk.bed.partial" "${PREF}.sunk.bed"
  rm -rf "${SCRATCH}/ctg.k31.meryl" "${SCRATCH}/ctg.unique.meryl"
fi

NAMES_BAM="${SCRATCH}/primary.sunk.names.bam"
COORD_BAM="${SCRATCH}/primary.sunk.coord.bam"
if [[ ! -f "${FOLDER}/hic_sunk_bam.done" ]]; then
  echo "[$(date '+%F %T')] Mapping 716 Gb GATC Hi-C via chromap & filtering SUNk-anchored pairs (MAPQ>=10, anchor>=50bp)..."
  (
    cd "${SCRATCH}"
    rm -f "${SCRATCH}"/chromap_hic.sam* "${NAMES_BAM}" "${COORD_BAM}" "${COORD_BAM}.csi"
    if [[ ! -s "${SCRATCH}/chromap.idx" ]]; then
      "${CHROMAP}" -i -k 19 -w 11 -r "${CONTIGS}" -o "${SCRATCH}/chromap.idx.tmp" 2> "${LOG_DIR}/03a_chromap_idx.log"
      mv -f "${SCRATCH}/chromap.idx.tmp" "${SCRATCH}/chromap.idx"
    fi
    if [[ ! -s "${SCRATCH}/chromap_hic.done" ]]; then
      "${CHROMAP}" --preset hic -k 19 -w 11 --remove-pcr-duplicates --SAM -t "${THREADS}" \
        -x "${SCRATCH}/chromap.idx" -r "${CONTIGS}" \
        -1 "${DATA_DIR}/zavitan_hic_R1.fq.gz" -2 "${DATA_DIR}/zavitan_hic_R2.fq.gz" \
        -o "${SCRATCH}/chromap_hic.sam" 2> "${LOG_DIR}/03b_chromap_map.log"
      touch "${SCRATCH}/chromap_hic.done"
    fi
    rm -f "${SCRATCH}/chromap.idx"
    "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" normalize-hi-c-names < "${SCRATCH}/chromap_hic.sam" \
      | "${SAMTOOLS}" sort -n -O SAM -@ 24 -m 3G -T "${SCRATCH}/nsort" - \
      | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" filter-hi-c --names-normalized \
          --mapq 10 --anchor-bp 50 "${PREF}.sunk.bed" "${PREF}.hic_anchor_counts.tsv" \
      | "${SAMTOOLS}" view -@ 16 -b -o "${NAMES_BAM}" -
    rm -f "${SCRATCH}/chromap_hic.sam" "${SCRATCH}/chromap_hic.done"
    "${SAMTOOLS}" sort -@ 24 -m 3G -T "${SCRATCH}/csort" -o "${COORD_BAM}" "${NAMES_BAM}"
    "${SAMTOOLS}" index -c -@ 16 "${COORD_BAM}"
  )
  touch "${FOLDER}/hic_sunk_bam.done"
fi

YAHS_FA="${FOLDER}/04.build/primary.yahs_scaffolds_final.fa"
YAHS_AGP="${FOLDER}/04.build/primary.yahs_scaffolds_final.agp"
if [[ ! -f "${FOLDER}/yahs.done" ]]; then
  echo "[$(date '+%F %T')] Running YaHS 1.2.2 (-e GATC -q 1 --telo-motif CCCTAAA --no-contig-ec)..."
  "${YAHS}" --file-type BAM -e GATC -q 1 --telo-motif CCCTAAA --no-contig-ec \
    -o "${SCRATCH}/primary.yahs" "${CONTIGS}" "${NAMES_BAM}" > "${LOG_DIR}/03c_yahs.log" 2>&1
  mv "${SCRATCH}/primary.yahs_scaffolds_final.fa" "${YAHS_FA}"
  mv "${SCRATCH}/primary.yahs_scaffolds_final.agp" "${YAHS_AGP}"
  "${SAMTOOLS}" faidx "${YAHS_FA}"
  touch "${FOLDER}/yahs.done"
fi

if [[ ! -f "${FOLDER}/juicebox.done" ]]; then
  echo "[$(date '+%F %T')] Building native Juicebox .hic matrix for BoundaryMatrix anti-bowtie verification..."
  "${JUICER}" pre -a -q 1 -o "${SCRATCH}/primary.juicebox" "${COORD_BAM}" "${YAHS_AGP}" "${CONTIGS}.fai" \
    > "${PREF}.juicebox.log" 2>&1
  for sidecar in "${SCRATCH}"/primary.juicebox.*; do
    [[ "${sidecar}" == "${SCRATCH}/primary.juicebox.txt" ]] || mv "${sidecar}" "${FOLDER}/"
  done
  awk '$1~/^PRE_C_SIZE:?$/{print $2, $3}' "${PREF}.juicebox.log" > "${PREF}.juicebox.sizes"
  "${JAVA}" -Djava.awt.headless=true -Xmx64G -jar "${JUICER_JAR}" pre \
    "${SCRATCH}/primary.juicebox.txt" "${PREF}.juicebox.hic.partial" "${PREF}.juicebox.sizes" \
    >> "${PREF}.juicebox.log" 2>&1
  mv "${PREF}.juicebox.hic.partial" "${PREF}.juicebox.hic"
  rm -f "${SCRATCH}/primary.juicebox.txt"
  touch "${FOLDER}/juicebox.done"
fi

# ==============================================================================
# 4. Core 14-Chromosome Orientation + Repeat BED + Core K-mer Existence
# ==============================================================================
if [[ ! -f "${FOLDER}/orient.done" ]]; then
  echo "[$(date '+%F %T')] Mapping WEW_new HC CDS & orienting core 14 chromosomes (chr1A-chr7B)..."
  "${MINIMAP2}" -x splice:hq -uf -c -N 10 -p 0.95 -I 16G -t "${THREADS}" \
    "${YAHS_FA}" "${REFS}/WEW_new.HC.cds.fa" > "${SCRATCH}/CDS.paf" 2> "${LOG_DIR}/03d_cds.log"
  "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" orient \
    "${YAHS_FA}" "${YAHS_AGP}" "${REFS}/WEW_new.HC.gff3" "${SCRATCH}/CDS.paf" \
    "${PREF}.oriented.fa" "${PREF}.oriented.agp" "${PREF}.orientation.tsv" \
    --min-identity 0.985 --min-rho 0.75
  touch "${FOLDER}/orient.done"
fi

if [[ ! -s "${PREF}.contig_repeats.bed" ]]; then
  echo "[$(date '+%F %T')] Annotating heterochromatin, rDNA, CentT566 & (GAA)n probes on contigs..."
  awk '/^>/{use=($0 ~ /^>(pSc119[.]2|pSc200|pSc250|TaiI|45S_rDNA|5S_rDNA|CentT566|GAA_sat|pAs1)\|/)} use' \
    "${REFS}/zavitan_heterochromatin_probes.fa" > "${SCRATCH}/sat_queries.fa"
  awk '/^>/{use=($0 ~ /^>(Cereba|Bilby|Quinta)\|/)} use' \
    "${REFS}/zavitan_heterochromatin_probes.fa" > "${SCRATCH}/retros.fa"
  "${MINIMAP2}" -x asm10 -c -N 50000 -p 0.5 -f 100000 -t "${THREADS}" -I 16G \
    "${CONTIGS}" "${SCRATCH}/retros.fa" > "${SCRATCH}/retros.paf" 2> "${LOG_DIR}/03e_retros.log"
  "${MAKEBLASTDB}" -dbtype nucl -in "${CONTIGS}" -out "${SCRATCH}/ctg_db" > "${LOG_DIR}/03e_blastdb.log"
  "${BLASTN}" -task blastn -word_size 11 -evalue 1e-5 -dust no -soft_masking false \
    -query "${SCRATCH}/sat_queries.fa" -db "${SCRATCH}/ctg_db" -num_threads "${THREADS}" \
    -perc_identity 80 -max_target_seqs 1000000 -outfmt '6 qseqid sseqid sstart send length qlen' \
    | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" repeat-bed --retro-paf "${SCRATCH}/retros.paf" \
    > "${PREF}.contig_repeats.bed.partial"
  mv "${PREF}.contig_repeats.bed.partial" "${PREF}.contig_repeats.bed"
fi

# ==============================================================================
# 5. Super-Scaffolding v2 -> v5 (BoundaryMatrix + Core GFA Overlap Deduplication) + GFA Subtelo Rescue
# ==============================================================================
if [[ ! -f "${FOLDER}/super_scaffold.done" ]]; then
  echo "[$(date '+%F %T')] Computing core 14-chr k=31 existence for cobiont/alt-bubble classification..."
  "${T2T_BIN}/seqkit" grep -r -p '^chr[1-7][AB]$' "${PREF}.oriented.fa" > "${SCRATCH}/core14.fa"
  rm -rf "${SCRATCH}/core14.k31.meryl"
  "${MERYL}" count k=31 memory=72g threads="${THREADS}" output "${SCRATCH}/core14.k31.meryl" "${SCRATCH}/core14.fa"
  "${LOOKUP}" -existence -sequence "${YAHS_FA}" -mers "${SCRATCH}/core14.k31.meryl" > "${PREF}.kmer_existence.tsv"
  rm -rf "${SCRATCH}/core14.k31.meryl" "${SCRATCH}/core14.fa"

  echo "[$(date '+%F %T')] Super-Scaffold Pass 1 (v2 baseline: arm completion + interstitial + 2-cap GFA chains)..."
  "${PY}" "${PORT}/stage3_super_scaffold.py" \
    --contigs "${CONTIGS}" \
    --gfa "${GRAPH}" \
    --yahs-fa "${YAHS_FA}" \
    --yahs-agp "${YAHS_AGP}" \
    --oriented-agp "${PREF}.oriented.agp" \
    --orientation-tsv "${PREF}.orientation.tsv" \
    --cds-paf "${SCRATCH}/CDS.paf" \
    --gff "${REFS}/WEW_new.HC.gff3" \
    --sunk-bed "${PREF}.sunk.bed" \
    --repeats-bed "${PREF}.contig_repeats.bed" \
    --juicebox-hic "${PREF}.juicebox.hic" \
    --juicebox-assembly "${FOLDER}/primary.juicebox.assembly" \
    --juicer-jar "${JUICER_JAR}" \
    --java "${JAVA}" \
    --hic-bin-size 50000 \
    --kmer-existence "${PREF}.kmer_existence.tsv" \
    --out-prefix "${PREF}.super_v2"

  echo "[$(date '+%F %T')] Mapping subgenome-unique SUNk markers & running Super-Scaffold Pass 2 (v4/v5 BoundaryMatrix + core GFA overlap dedup)..."
  "${MINIMAP2}" -x sr -c -I 16G -t "${THREADS}" "${YAHS_FA}" "${REFS}/WEW_new.sunk_probes.fa" \
    > "${SCRATCH}/wew_sunk_on_yahs.paf" 2> "${LOG_DIR}/03f_sunk_markers.log"

  "${PY}" "${PORT}/stage3_super_scaffold.py" \
    --contigs "${CONTIGS}" \
    --gfa "${GRAPH}" \
    --yahs-fa "${YAHS_FA}" \
    --yahs-agp "${YAHS_AGP}" \
    --oriented-agp "${PREF}.oriented.agp" \
    --orientation-tsv "${PREF}.orientation.tsv" \
    --cds-paf "${SCRATCH}/CDS.paf" \
    --gff "${REFS}/WEW_new.HC.gff3" \
    --sunk-bed "${PREF}.sunk.bed" \
    --repeats-bed "${PREF}.contig_repeats.bed" \
    --juicebox-hic "${PREF}.juicebox.hic" \
    --juicebox-assembly "${FOLDER}/primary.juicebox.assembly" \
    --juicer-jar "${JUICER_JAR}" \
    --java "${JAVA}" \
    --hic-bin-size 50000 \
    --kmer-existence "${PREF}.kmer_existence.tsv" \
    --baseline-agp "${PREF}.super_v2.agp" \
    --baseline-unplaced-audit "${PREF}.super_v2.unplaced_audit.tsv" \
    --deduplicate-core-gfa-overlaps \
    --lo7-paf "${SCRATCH}/wew_sunk_on_yahs.paf" \
    --lo7-markers "${REFS}/WEW_new.sunk_markers.tsv" \
    --out-prefix "${PREF}.super_v5"

  echo "[$(date '+%F %T')] Running Winnowmap UL-ONT contig mapping & Pass 3 GFA Subtelomere Rescue..."
  rm -rf "${SCRATCH}/ctg.k15.meryl"
  "${MERYL}" count k=15 threads="${THREADS}" memory=48g output "${SCRATCH}/ctg.k15.meryl" "${CONTIGS}"
  "${MERYL}" print greater-than distinct=0.9998 "${SCRATCH}/ctg.k15.meryl" > "${SCRATCH}/ctg.repetitive.txt"
  rm -rf "${SCRATCH}/ctg.k15.meryl"
  "${WINNOWMAP}" -W "${SCRATCH}/ctg.repetitive.txt" -x map-ont -I 16G -c -t "${THREADS}" \
    "${CONTIGS}" "${DATA_DIR}/zavitan_ont_ge30k.fq.gz" > "${SCRATCH}/ont_ctg.paf" 2> "${LOG_DIR}/03g_ont_ctg.log"

  "${PY}" "${PORT}/stage3_gfa_subtelo_rescue.py" \
    "${PREF}.super_v5.fa" "${PREF}.super_v5.agp" \
    "${CONTIGS}" "${GRAPH}" "${PREF}.sunk.bed" "${SCRATCH}/ont_ctg.paf" "${PREF}.contig_repeats.bed" \
    "${PREF}.scaffolded.fa" "${PREF}.scaffolded.agp" "${FOLDER}/subtelo_rescue_evidence.tsv"
  "${SAMTOOLS}" faidx "${PREF}.scaffolded.fa"

  # CENH3 14/14 short-arm-left centromere audit
  CENH3_DIR="${DATA_DIR}/CENH3_clean"
  if [[ -s "${CENH3_DIR}/zavitan-CENH3_trim2_1P.fq.gz" && -s "${CENH3_DIR}/zavitan-input_trim2_1P.fq.gz" ]]; then
    echo "[$(date '+%F %T')] Mapping Zavitan CENH3 & input ChIP-seq to verify 14/14 centromere polarity..."
    "${BOWTIE2_BUILD}" --threads "${THREADS}" "${PREF}.scaffolded.fa" "${SCRATCH}/bt2_scaf" > "${LOG_DIR}/03h_bt2_idx.log" 2>&1
    for tag in CENH3 input; do
      "${BOWTIE2}" --very-sensitive -p "${THREADS}" -x "${SCRATCH}/bt2_scaf" \
        -1 "${CENH3_DIR}/zavitan-${tag}_trim2_1P.fq.gz" \
        -2 "${CENH3_DIR}/zavitan-${tag}_trim2_2P.fq.gz" 2> "${LOG_DIR}/03h_bt2_${tag}.log" \
        | "${SAMTOOLS}" view -f 66 -F 3852 -q 20 - \
        | "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" fragments > "${SCRATCH}/${tag}.fragments.tsv"
    done
    "${PY}" "${PORT}/stage3_sunk_graph_scaffold.py" cenh3 \
      "${PREF}.scaffolded.fa" "${SCRATCH}/CENH3.fragments.tsv" "${SCRATCH}/input.fragments.tsv" "${PREF}.cenh3.tsv"
  fi

  rm -f "${PREF}.oriented.fa" "${PREF}.super_v2.fa" "${PREF}.super_v5.fa"
  rm -rf "${SCRATCH}"
  touch "${FOLDER}/super_scaffold.done"
fi

echo "[$(date '+%F %T')] Stage 03 Super-Scaffolding completed."
