#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C TMPDIR="$PWD"
# Pfam 35.0, preserve model-specific gathering thresholds
awk '/^HMMER3/{record=$0 ORS;yes=0;next}
 /^NAME /{yes=($2~/^(LRR(_|$)|NB-ARC$|TIR(_|$)|RPW8$|Pkinase$|Pkinase_Tyr$|START$|PK_Tyr_Ser-Thr$|Lectin_legB$|B_lectin$|S_locus_glycop$|WAK(_|$)|LysM$|Malectin)/)}
 {record=record $0 ORS}
 /^\/\//{if(yes) printf "%s", record}' "$PFAM" >selected.hmm
grep '^NAME' selected.hmm
grep -q PF00931 selected.hmm
hmmsearch --noali --cut_ga --cpu 8 --domtblout hc.dom.tmp selected.hmm TdZav_T2T_v2.HC.pep.fa >/dev/null
mv hc.dom.tmp hc.dom

