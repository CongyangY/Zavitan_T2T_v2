"""Run with Python >=3.8 in 09_release_packages. Keep the source FASTA bytes for all shards."""
from pathlib import Path
import subprocess as sp, os, hashlib, shutil
from concurrent.futures import ThreadPoolExecutor
root=Path('..')
pol=root/'05_polish'
rep=root/'07_repeat_cent_telo'
assets=Path('github_release_assets')
assets.mkdir(exist_ok=True)
tag='TdZav_T2T_v2'
original=pol/(tag+'.fa')
chrom=pol/'Zavitan_T2T_v2.chr.fa'
genes={tag+'.HC.'+s:root/'08_gene_tcar'/(tag+'.HC.'+s) for s in ['gff3','cds.fa','pep.fa','fusion_summary.tsv']}
ann={**genes,tag+'.HiTE_TE.gff':rep/'HiTE_out/HiTE.gff',
     tag+'.TRASH_satellites.gff3':rep/'TRASH_out/TRASH_Zavitan_T2T_v2.chr.fa.gff3',
     tag+'.TRF_tandem.bed':rep/'TRF_out/Zavitan_T2T_v2.trf.bed',
     tag+'.TRASH_regions.bed':rep/'TRASH_out/Zavitan_T2T_v2.regions.bed'}
def link(p):
    dest=assets/p.name
    if not dest.exists(): os.link(p,dest)
    assert dest.samefile(p)
def compress(item):
    name,src=item
    dst=Path(name+'.gz')
    tmp=Path(str(dst)+'.tmp')
    if not dst.exists():
        with tmp.open('wb') as f: sp.run(['pigz','-n','-p','5','-c',str(src)],stdout=f,check=True)
        sp.run(['gzip','-t',str(tmp)],check=True)
        tmp.rename(dst)
    if name in ann: link(dst)
    else: shutil.copyfile(str(src)+'.fai',name+'.fai')
    print(dst,dst.stat().st_size,flush=True)
def split():
    chs=[r.split()[0] for r in open(str(chrom)+'.fai')]
    groups={k:[] for k in chs+['unplaced']}
    with original.open('rb') as f, (assets/'record_order.txt').open('w') as out:
        off=0
        for line in open(str(original)+'.fai'):
            k,n,start,width,step=line.split()
            n,start,width,step=map(int,(n,start,width,step))
            f.seek(off)
            assert f.read(start-off).split()[0]==b'>'+k.encode(),k
            print(k,file=out)
            end=start+n+(n+width-1)//width*(step-width)
            groups[k if k in chs else 'unplaced'].append((off,end-off))
            off=end
        assert off==original.stat().st_size
    def part(k):
        path=assets/(tag+'.'+k+'.fa.gz')
        if path.exists():return
        tmp=str(path)+'.tmp'
        with original.open('rb') as f,open(tmp,'wb') as out:
            with sp.Popen(['pigz','-n','-p','3'],stdin=sp.PIPE,stdout=out) as proc:
                for off,n in groups[k]:
                    f.seek(off)
                    while n:
                        buf=f.read(min(n,4194304))
                        if not buf: raise EOFError(k)
                        proc.stdin.write(buf)
                        n-=len(buf)
                proc.stdin.close()
                if proc.wait():raise RuntimeError(k)
        sp.run(['gzip','-t',tmp],check=True)
        os.rename(tmp,path)
        print(path,flush=True)
    with ThreadPoolExecutor(3) as pool: list(pool.map(part,groups))
def checks():
    with (assets/'genome.sha256').open('w') as f:
        for src in (original,chrom):
            sp.run(['sha256sum',src.name],cwd=pol,stdout=f,check=True)
with ThreadPoolExecutor(5) as pool:
    tasks=[pool.submit(split),pool.submit(checks)]
    list(pool.map(compress,{tag+'.genome_all.fa':original,chrom.name:chrom,**ann}.items()))
    for t in tasks:t.result()
for name,source in [('HiTE.tbl','HiTE_out/HiTE.tbl'),('TRF_summary.tsv','TRF_out/Zavitan_T2T_v2.trf_summary.tsv')]:
    dst=Path(tag+'.'+name)
    if not dst.exists(): shutil.copyfile(rep/source,dst)
    link(dst)
print('Compression complete',flush=True)
