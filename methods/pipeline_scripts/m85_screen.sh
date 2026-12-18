#!/bin/bash
# In 04_gapclose/m85. Same two minimap2 passes as HPhase screen_reads
# and _window_candidates, streaming complete FASTA records from pass.fastq.gz.
set -euo pipefail
export LC_ALL=C PATH=$PWD/../../00_env/t2t_tools/bin:$PATH
slot=$1 count=$2 threads=$3
mkdir -p fresh
mm=(minimap2 -x map-ont -k 17 -w 15 -I 24G -f 100 --secondary=no -t "$threads")
for ((i=slot;i<10000;i+=count)); do
  printf -v part '%04d' "$i"
  src=all/$part.fa
  dst=fresh/$part
  if [[ -f $dst.paf ]]; then continue; fi
  until [[ -s $src ]]; do
    if [[ -f all.ready && ! -s $src ]]; then exit 0; fi
    sleep 4
  done
  echo "$(date) $part"
  "${mm[@]}" missing.fa "$src" 2>"$dst.screen.log" |
    awk 'BEGIN{FS="\t"}
    NR==FNR{x[$1]=$5<20000?$5:20000;y[$1]=x[$1]+$7;next}
    {if(q!=$1){q=$1;ok=0} if(ok)next
     a=$8;b=$9;left=$3;right=$2-$4;if($5=="-"){tmp=left;left=right;right=tmp}
     for(i=0;i<2;i++){pos=i==0?x[$6]:y[$6];d=i==0?pos-b:a-pos;t=i==0?right:left
      if((d>=0&&d<=4500&&t>=100)||(4500<d&&d<=50000&&t+1500>=d)||(a<pos&&pos<b)){print $1;ok=1;break}}
    }' events.tsv - >"$dst.ids"
  if [[ -s $dst.ids ]]; then
    awk 'NR==FNR{n[">"$1];next}/^>/{ok=$1 in n}ok{print}' "$dst.ids" "$src" |
      "${mm[@]}" -c missing.fa - 2>"$dst.cigar.log" |
      awk -F'\t' 'NR==FNR{x[$1]=$5<20000?$5:20000;y[$1]=x[$1]+$7;next}
      ($8<=x[$6]-2000 && $9>=x[$6])||($8<=y[$6] && $9>=y[$6]+2000)' events.tsv - >"$dst.tmp"
  else
    : >"$dst.tmp"
  fi
  mv "$dst.tmp" "$dst.paf"
done
