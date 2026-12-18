"""Union bases within each repeat class. One chromosome in memory."""
from collections import defaultdict
import csv,itertools,bisect
B=2000000
rep='../07_repeat_cent_telo/'
lengths={x.split()[0]:int(x.split()[1]) for x in open('../05_polish/Zavitan_T2T_v2.chr.fa.fai')}
genes=defaultdict(list)
for r in csv.DictReader(open('../08_gene_tcar/TdZav_T2T_v2.HC.fusion_summary.tsv'),delimiter='\t'):
    genes[r['chrom']].append((r['gene_id'],int(r['start'])-1,int(r['end']),r['strand']))
labels='Gypsy Copia DNA LTR TRASH TRF'.split()
bins={(c,i):dict.fromkeys(labels,0) for c,n in lengths.items() for i in range(0,n,B)}
def intervals(name):
    for line in open(rep+name):
        a=line.split()
        if not a:continue
        if name.startswith('HiTE'):
            if not a[0].isdigit():continue
            ch=a[4]
            fam=a[10]
            if fam.startswith('LTR'):
                cls='Gypsy' if 'Gypsy' in fam else ('Copia' if 'Copia' in fam else 'LTR')
            elif fam.split('/')[0]=='DNA':cls='DNA'
            else:continue
            yield ch,int(a[5])-1,int(a[6]),cls
        else:yield a[0],int(a[1]),int(a[2]),name.split('_')[0]
def union(c,L,cls):
    m=[]
    for s,e in sorted(L):
        assert 0<=s<e<=lengths[c]
        if m and s<=m[-1][1]:m[-1][1]=max(e,m[-1][1])
        else:m.append([s,e])
    for s,e in m:
        for k in range(s//B*B,e,B):bins[c,k][cls]+=min(e,k+B)-max(s,k)
    starts=[s for s,e in m]
    def overlap(x,y):
        return sum(min(y,e)-max(x,s) for s,e in m[bisect.bisect_right(starts,x)-1 if starts and x>=starts[0] else 0:bisect.bisect_left(starts,y)] if x<e and y>s)
    return overlap
with open('derived/flanks.tsv','w') as out:
    print('gene_id','up_bp','down_bp','up_LTR','down_LTR','up_DNA','down_DNA',sep='\t',file=out)
    for file in ('HiTE_out/HiTE.out','TRASH_out/Zavitan_T2T_v2.regions.bed','TRF_out/Zavitan_T2T_v2.trf.bed'):
        seen=set()
        for c,g in itertools.groupby(intervals(file),key=lambda a:a[0]):
            assert c not in seen
            seen.add(c)
            d=defaultdict(list)
            for _,s,e,k in g:
                d[k].append((s,e))
                if k in ('Copia','Gypsy'):d['LTR'].append((s,e))
            calls={k:union(c,v,k) for k,v in d.items()}
            if file.startswith('HiTE'):
                for gid,s,e,strand in genes[c]:
                    sides=[(max(0,s-5000),s),(e,min(lengths[c],e+5000))]
                    if strand=='-':sides.reverse()
                    print(gid,*(b-a for a,b in sides),*(calls[k](a,b) for k in ('LTR','DNA') for a,b in sides),sep='\t',file=out)
        assert seen==set(lengths)
with open('derived/bins.tsv','w') as out:
    print('chr','start0','end0',*labels,sep='\t',file=out)
    for (c,i),row in bins.items():print(c,i,min(i+B,lengths[c]),*row.values(),sep='\t',file=out)
