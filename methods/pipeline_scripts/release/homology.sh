#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C TMPDIR="$PWD"
pep=TdZav_T2T_v2.HC.pep.fa
export pep
awk '/^>/{f=substr($1,12,1)".faa"; if(f!="A.faa" && f!="B.faa")exit 1} {print >f}' "$pep"
for file in A B WEW_new.HC v2 swiss; do
 case $file in
 WEW_new.HC) fa=$file.aa;;
 v2) fa=$pep;;
 swiss) fa=${SWISS:-../swiss.fa};;
 *) fa=$file.faa;;
 esac
 diamond makedb --threads 16 --in "$fa" -d "$file" --quiet
done
align(){
 local name=$1 db=$2 q=$3 n=$4 threads=$5
 echo "$(date) $name"
 diamond blastp --quiet --threads "$threads" -d "$db" -q "$q" --sensitive --evalue 1e-10 -k "$n" --outfmt 6 qseqid sseqid bitscore pident qcovhsp scovhsp evalue --max-hsps 1 -o "$name.tmp"
 mv "$name.tmp" "$name.hits"
 echo "$(date) $name done"
}
align ab B A.faa 20 12 & p1=$!
align ba A B.faa 20 12 & p2=$!
align old v2 WEW_new.HC.aa 30 12 & p3=$!
align new WEW_new.HC "$pep" 100 12
wait "$p1"; wait "$p2"; wait "$p3"
align annotation swiss "$pep" 5 28
python3 - "${SWISS:-../swiss.fa}" <<'PY'
import sys
hits={l.split()[1] for l in open('annotation.hits')}
with open('swiss.tsv','w') as f:
 for line in open(sys.argv[1]):
  if line[0]=='>':
   k,s=line[1:].rstrip().split(maxsplit=1)
   if k in hits: print(k,s.split(' OS=')[0],sep='\t',file=f)
PY
