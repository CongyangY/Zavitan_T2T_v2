#!/bin/bash
# Independent diagnostics only. Run from 04_gapclose/m85 after verify-patches.
# The ONT review set never includes edits already supported by HiFi.
set -euo pipefail
export LC_ALL=C PATH=$PWD/../../00_env/t2t_tools/bin:$PATH PYTHONPATH=$PWD/../../scripts/hphase_port PYTHONDONTWRITEBYTECODE=1
mkdir -p supported
if [[ ! -s supported/competitive.paf ]]; then
  python3 - <<'PY'
from competitive_ont import Fasta, read_table
g=Fasta('../primary.gapfilled.fa')
with open('supported/targets.fa','w') as out:
    for r in read_table('events.tsv'):
        if r['object_id'] in ('chr1A','chr5A','chr6A','chr7A') and r['reason']=='depth_supported':
            print('>'+r['id'],g.fetch(r['object_id'],int(r['start0'])-20000,int(r['end0'])+20000),sep='\n',file=out)
PY
  mm=(minimap2 -x map-ont -k17 -w15 -I24G -f100 --secondary=no -c -t 8)
  "${mm[@]}" supported/targets.fa cached.fa >supported/cache.paf 2>supported/cache.log
  python3 - <<'PY'
from competitive_ont import read_table, select
events={r['id']:r for r in read_table('events.tsv')}
select(events,['supported/cache.paf'],['cached.fa'],'supported/span.fa','supported/selected.tsv')
PY
  "${mm[@]}" -K2G genome.mmi supported/span.fa >supported/competitive.tmp 2>supported/competitive.log
  mv supported/competitive.tmp supported/competitive.paf
fi
python3 - <<'PY'
import pysam
from statistics import median
from competitive_ont import Fasta, read_table, write_table, depths, _windows

genome=Fasta('../primary.gapfilled.fa')
events={}
for r in read_table('../verify_patches_hphase_audit.tsv'):
    if r['object_id'] in ('chr1A','chr5A','chr6A','chr7A'):
        r['start0'],r['end0']=int(r['start0']),int(r['end0'])
        events[r['id']]=r
names={k:set() for k,r in events.items() if r['hifi_reason']=='depth_supported'}
for row in read_table('supported/selected.tsv'):
    names[row['id']].add(row['qname'])
evidence,mq=depths('supported/competitive.paf',events,names,genome)
rows=[]
with pysam.AlignmentFile('../hifi.gapfilled.round1.bam','rb',require_index=True) as bam:
    for k,r in events.items():
        c,x,y=r['object_id'],r['start0'],r['end0']
        spans={}
        for hit in bam.fetch(c,x-2000,y+2000):
            if hit.flag & 3844 or hit.mapping_quality==255:
                continue
            if hit.reference_start<=x-2000 and hit.reference_end>=y+2000:
                spans[hit.query_name]=hit.mapping_quality
        if k in evidence:
            bins=evidence[k]
            left,right,inner=_windows(x,y,genome.records[c][0])
            lhs=median(bins[b] for b in left if b[1]<=x)
            rhs=median(bins[b] for b in right if b[0]>=y)
            low=min(max(bins[a],bins[b]) for group in (left,right,inner) for a,b in zip(group,group[1:]))
            ont=('selected_cache_diagnostic',len(names[k]),len(mq[k]),sum(m>=20 for m in mq[k].values()),lhs,rhs,low)
        else:
            ont=('competitive_ont_review',r['ont_candidates'],r['ont_spanning'],r['ont_mapq20'],
                 r['ont_left_flank'],r['ont_right_flank'],r['ont_lowest_adjacent_pair_max'])
        rows.append((k,c,x,y,r['reason'],len(spans),sum(m>=20 for m in spans.values()),*ont))
fields='id chromosome start0 end0 reason hifi_primary_spans hifi_primary_mapq20 ont_source ont_candidates ont_spans ont_mapq20 ont_left_flank ont_right_flank ont_lowest_adjacent_pair_max'
write_table('../key_patch_spans.tsv.tmp',fields.split(),rows)
PY
mv ../key_patch_spans.tsv.tmp ../key_patch_spans.tsv
