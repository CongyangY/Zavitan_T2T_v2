#!/usr/bin/env bash
# Independent genome search of every NB-ARC-bearing CDS against the other subgenome.
set -euo pipefail
ref=../05_polish/Zavitan_T2T_v2.chr.fa
for s in A B; do
   if [[ $s == A ]];then target=B;else target=A;fi
   awk -v s="$s" 'NR==FNR{if ($2=="NB-ARC") ids[$1]=1;next}
    /^>/{gene=substr($2,6);keep=((gene in ids) && substr(gene,11,1)==s)}keep' domains.tsv ../08_gene_tcar/TdZav_T2T_v2.HC.cds.fa >"NB.$s.fa"
   test -s "NB.$s.fa"
   samtools faidx "$ref" chr{1..7}"$target" | minimap2 -t 10 -I 10G -cx splice:hq -uf - "NB.$s.fa" | cut -f1-12 >"derived/NB.$s.paf"
done
