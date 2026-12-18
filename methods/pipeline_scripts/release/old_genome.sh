#!/usr/bin/env bash
set -euo pipefail
# CDS to the independent comparison FASTA. Retain both primary and alternative placements.
minimap2 -t 16 -I 16G -cx splice:hq -uf --secondary=yes -N 5 ../06_qc/WEW_new_NG2026/_scratch/WEW_new_NG2026.fa ../08_gene_tcar/TdZav_T2T_v2.HC.cds.fa 2>cds.log |
  cut -f1-12 >derived/old_cds.paf.tmp
mv derived/old_cds.paf.tmp derived/old_cds.paf
