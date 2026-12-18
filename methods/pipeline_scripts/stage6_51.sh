#!/bin/bash
set -euo pipefail
root=/srv/zavitan/ssd/Zavitan_T2T_v2_eviann51
cd "$root"
export PYTHONDONTWRITEBYTECODE=1 PATH=$HOME/sofw/EviAnn-2.0.2/bin:$HOME/mambaforge/envs/EviAnn/bin:$PATH
case "$1" in
prep)
  src=/srv/zavitan/input
  for a in "$src"/raw/RNA/clean/*_1P.fq.gz; do
    b=${a%1P.fq.gz}2P.fq.gz
    test -s "$a" && test -s "$b" || exit 1
    echo "$a $b fastq"
  done > pairs
  test "$(wc -l < pairs)" = 10
  awk '/^>/{id=sprintf("ZEST%09d",++i); print id"\t"substr($0,2) > "ids.tsv"; print ">"id; next}1' "$src/result/anno/RNA/EviAnn/WEW_new.fa.transcripts.fasta" > est.fa
  cp "$HOME/Public/Triticeae_protein.fasta" proteins.fa
  gzip -dc "$HOME/Public/uniprot_sprot.fasta.gz" > swiss.fa
  ;;
smoke|production)
  cd "$1"
  for f in genome.fa ../{est.fa,proteins.fa,swiss.fa,pairs}; do test -s "$f"; done
  [[ ! -f eviann.done ]] || exit 0
  export TMPDIR=$PWD
  wget(){ echo 'Download blocked' >&2; exit 1; }
  minimap2(){ command minimap2 -I 16G "$@"; }
  export -f wget minimap2
  bash "$HOME/sofw/EviAnn-2.0.2/bin/eviann.sh" -t "$2" -g genome.fa -r pairs -e ../est.fa -p ../proteins.fa -s ../swiss.fa -f
  grep -q $'\tCDS\t' genome.fa.pseudo_label.gff
  for i in $(seq 0 "$(wc -l <pairs)"); do grep -q $'\ttranscript\t' "tissue$i.bam.sorted.bam.gtf"; done
  test -f functional.success
  for ext in pseudo_label.gff proteins.fasta transcripts.fasta; do test -s "genome.fa.functional_note.$ext"; done
  touch eviann.done
  ;;
esac
