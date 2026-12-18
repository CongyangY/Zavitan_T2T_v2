#!/usr/bin/env bash
# Run in the quantification directory with featureCounts 2.1.1 and samtools on PATH.
set -euo pipefail
export TMPDIR="$PWD" LC_ALL=C
featureCounts -v
python3 - <<'PY'
out={k:open(k+'.saf','w') for k in ('exon','CDS')}
for f in out.values(): print("GeneID\tChr\tStart\tEnd\tStrand",file=f)
tx={}
genes=set()
for line in open("TdZav_T2T_v2.HC.gff3"):
    if line.startswith('#'): continue
    ch,_,kind,s,e,_,strand,_,attr=line.strip().split('\t')
    a=dict(kv.split('=',1) for kv in attr.strip(';').split(';'))
    if kind=='gene': genes.add(a['ID'])
    if kind=='mRNA': tx[a['ID']]=a['Parent']
    if kind in out: print(tx[a['Parent']],ch,s,e,strand,sep='\t',file=out[kind])
assert len(genes)==len(tx)==58243 and set(tx.values())==genes
PY
export BAM_DIR=${BAM_DIR:-../production}
samtools quickcheck -v "$BAM_DIR"/tissue{1..10}.bam.sorted.bam
for mode in exon CDS;do
  export mode
  seq 10 | xargs -n 1 -P 4 bash -ec '
    f=$mode.$1
    if [[ -s $f.counts && -s $f.counts.summary ]]; then exit; fi
    echo "$(date) $f"
    featureCounts -F SAF -a "$mode.saf" -p --countReadPairs -B -C -s 0 -T 8 --tmpDir "$PWD" -o "$f.tmp" "$BAM_DIR/tissue$1.bam.sorted.bam" > "$f.log" 2>&1
    test "$(wc -l < "$f.tmp")" -eq 58245
    mv "$f.tmp.summary" "$f.counts.summary"
    mv "$f.tmp" "$f.counts"
    echo "$(date) finished $f"
  ' _
done
