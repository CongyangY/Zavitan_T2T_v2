"""Local CIGAR liftover and end comparisons. Coordinates are 0-based, half-open."""
from pathlib import Path
import csv, pysam, subprocess, re, tempfile, sys
from concurrent.futures import ThreadPoolExecutor
ref='../05_polish/Zavitan_T2T_v2.chr.fa'
v='../04_gapclose/primary.verified.fa'
old='../06_qc/WEW_new_NG2026/_scratch/WEW_new_NG2026.fa'
out=Path('derived')
out.mkdir(exist_ok=True)
def align(q,t,local=False):
    with tempfile.TemporaryDirectory(dir='.') as d:
        for k,seq in (('q',q),('t',t)):
            (Path(d)/k).write_text('>'+k+'\n'+seq+'\n')
        paf=subprocess.check_output(['minimap2','-t','1','-cx','asm5',*(['-z','15000,15000','-r','10000,20000'] if local else []),'--secondary=no',d+'/t',d+'/q'],text=True,stderr=subprocess.DEVNULL)
        for row in paf.splitlines():
            a=row.split()
            if a[4]=='+' and int(a[11])>=20:
                yield [*map(int,[a[2],a[3],a[7],a[8],a[9],a[10],a[11]]),next(f[5:] for f in a[12:] if f.startswith('cg:Z:'))]
def lift(pos,a):
    q,_,t=a[:3]
    for n,op in re.findall(r'(\d+)([MID])',a[-1]):
        n=int(n)
        if op=='D':t+=n
        else:
            if q<=pos<=q+n:return t+(pos-q if op=='M' else 0)
            if op=='M':t+=n
            q+=n
    raise ValueError(pos)
def event(e):
    k=e['id']
    c=e['verified_object']
    x,y=int(e['verified_start0']),int(e['verified_end0'])
    lo=max(0,x-50000)
    t0=max(0,lo-200000)
    with pysam.FastaFile(v) as f,pysam.FastaFile(ref) as g:
        seq=f.fetch(c,lo,y+50000)
        tar=g.fetch(c,t0,y+250000)
    if seq in tar and tar.count(seq)==1:
        shift=t0+tar.index(seq)-lo
        return (k,c,x,y,x+shift,y+shift,'exact',1,e['kind'],e['status'],e['reason'])
    hits=[a for a in align(seq,tar,True) if a[0]<=x-lo<=y-lo<=a[1]]
    if len(hits)!=1:raise ValueError((k,c,x,y,len(hits)))
    a=hits[0]
    return (k,c,x,y,t0+lift(x-lo,a),t0+lift(y-lo,a),a[6],round(a[4]/a[5],7),e['kind'],e['status'],e['reason'])
def ends(item):
    c,side=item
    with pysam.FastaFile(old) as f,pysam.FastaFile(ref) as g:
        l,r=f.get_reference_length(c),g.get_reference_length(c)
        q0,t0=(0,0) if side=='left' else (l-4000000,r-16000000)
        hits=[a for a in align(f.fetch(c,q0,q0+4000000),g.fetch(c,t0,t0+16000000)) if a[4]>=100000 and a[4]/a[5]>=.98]
    if not hits:return c,side,l,r,'NA','NA','NA','NA','NA','NA'
    a=min(hits,key=lambda a:a[0] if side=='left' else -a[1])
    old_tail,new_tail=(a[0],a[2]) if side=='left' else (4000000-a[1],16000000-a[3])
    return c,side,l,r,old_tail,new_tail,new_tail-old_tail,a[6],a[4],round(a[4]/a[5],6)
with ThreadPoolExecutor(5) as pool:
    events=[e for e in csv.DictReader(open('../04_gapclose/verify_patches_hphase_audit.tsv'),delimiter='\t') if e['decision']=='retain']
    with open(out/'patches.tsv','w') as f:
        print('event chr verified_start0 verified_end0 start0 end0 MAPQ identity kind tier support'.replace(' ','\t'),file=f)
        for row in pool.map(event,events):print(*row,sep='\t',file=f)
    with open(out/'ends.tsv','w') as f:
        print('chr side old_length new_length old_tail new_tail delta MAPQ matches identity'.replace(' ','\t'),file=f)
        with pysam.FastaFile(ref) as g:
            for row in pool.map(ends,[(ch,s) for ch in g.references for s in ['left','right']]):print(*row,sep='\t',file=f)
