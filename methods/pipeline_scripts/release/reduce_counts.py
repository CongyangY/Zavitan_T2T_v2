import csv, os, re
from pathlib import Path
out=Path('reduced')
out.mkdir(exist_ok=True)
labels=[Path(r.split()[0]).name.split('_trim2')[0] for r in open('../production/pairs')]
assert len(labels)==10
for mode in ('exon','CDS'):
    qc={}
    mat={}
    for i,lab in enumerate(labels,1):
        base=f'{mode}.{i}.counts'
        with open(base) as f:
            next(f)
            head=next(f)
            assert head.rstrip().endswith(f'/tissue{i}.bam.sorted.bam')
            for line in f:
                a=line.rstrip().split('\t')
                gene,n,c=a[0],int(a[5]),int(a[6])
                vals=mat.setdefault(gene,[n])
                assert vals[0]==n and len(vals)==i
                vals.append(c)
        with open(base+'.summary') as f:
            next(f)
            for k,c in csv.reader(f,delimiter='\t'):
                qc.setdefault(k,[]).append(int(c))
        assert sum(v[i] for v in mat.values())==qc['Assigned'][-1] and len(mat)==58243
    for k,rows,head in (('counts',mat,['gene_id','length_bp']),('summary',qc,['category'])):
        with (out/(mode+'.'+k+'.tsv')).open('w') as f:
            print(*head,*labels,sep='\t',file=f)
            for gid,v in rows.items():print(gid,*v,sep='\t',file=f)
