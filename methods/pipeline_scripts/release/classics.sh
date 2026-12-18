#!/usr/bin/env bash
set -euo pipefail
awk '/^>/{take=tolower($0)~/ (pm41b?|wheat tandem kinase 1|wheat kinase-start domain protein|wtk1|wks1|yr15|yr36)( |[.\[]|$)/ && $0!~/partial/; if(take) print substr($0,2) >"reduced/references.txt"} take' "${TRITICEAE:-../proteins.fa}" >classic.fa
diamond blastp -q classic.fa -d v2.dmnd -o reduced/classics.tsv --threads 4 --very-sensitive -k 10 -e 1e-10 --outfmt 6 qseqid sseqid bitscore pident qcovhsp scovhsp evalue --quiet
wc -l reduced/{classics.tsv,references.txt}
