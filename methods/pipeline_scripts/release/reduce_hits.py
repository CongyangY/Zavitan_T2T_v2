"""Collapse isoforms, retain tied best genes as ambiguous. DIAMOND output is HSP-based."""
from pathlib import Path
import itertools
out=Path('reduced')
out.mkdir(exist_ok=True)
for name in ('ab','ba','old','new','annotation'):
    best={}
    desc=dict(line.strip().split('\t',1) for line in open('swiss.tsv')) if name=='annotation' else {}
    with open(name+'.hits') as f:
        for line in f:
            q,t,b,p,x,y,e=line.rstrip().split('\t')
            a=q.rsplit('.',1)[0]
            g=t if name=='annotation' else t.rsplit('.',1)[0]
            score=(float(b),min(float(x),float(y)),float(p))
            prev=best.get(a)
            if prev and prev[0][0]>score[0]: continue
            if not prev or prev[0][0]<score[0]:
                best[a]=(score,{g},[a,g,b,p,x,y,e,q,t])
            else:
                prev[1].add(g)
                if prev[0]<score:best[a]=(score,prev[1],[a,g,b,p,x,y,e,q,t])
    with open(out/(name+'.tsv'),'w') as f:
        print('q','t','bits','pid','qcov','tcov','e','qid','tid','ntop','description',sep='\t',file=f)
        for _,s,r in best.values():print(*r,len(s),desc.get(r[1],''),sep='\t',file=f)
    print(name,len(best),flush=True)
with open(out/'domains.tsv','w') as f:
    print('gene_id','model','accession','i_E','score','start','end','hmm_fraction',sep='\t',file=f)
    for line in open('hc.dom'):
        if line.startswith('#'):continue
        a=line.split()
        print(a[0].rsplit('.',1)[0],a[3],a[4],a[12],a[13],a[17],a[18],round((int(a[16])-int(a[15])+1)/int(a[5]),4),sep='\t',file=f)
