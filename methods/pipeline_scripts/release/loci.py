"""Physical neighborhoods, protein architectures and coexpression, without phenotype imputation."""
from pathlib import Path
import pandas as pd,numpy as np,re,itertools,shutil
from scipy import stats as st
r=Path('release_repo/rnaseq_insights')
src=Path('release_repo/benchmarks/source_data')
w=Path('.release_work')
d=w/'derived';a=w/'reduced'
read=pd.read_table
def save(x,name,index=False):x.to_csv(r/(name+'.tsv'),sep='\t',index=index,na_rep='NA',float_format='%.9g')
G=read(r/'gene_profiles.tsv',index_col=0)
T=read(r/'exon_TPM.tsv',index_col=0)
P=pd.read_pickle(w/'public.pkl') # generated locally by expression.py
D=read(r/'syntenic_dyads.tsv')
domains=read(a/'domains.tsv')
save(domains,'Pfam_domains')
shutil.copyfile(d/'flanks.tsv',r/'repeat_flanks.tsv')
H=read(r/'legacy_protein_map.tsv',index_col=0)
def paf(name):
    t=read(d/name,header=None,names='gene_id qlen qs qe strand target length ts te matches block mapq'.split())
    t['gene_id']=t.gene_id.str.rsplit('.',n=1).str[0]
    t['coverage']=(t.qe-t.qs)/t.qlen;t['identity']=t.matches/t.block
    return t.sort_values(['matches','mapq'],ascending=False).drop_duplicates('gene_id').set_index('gene_id')
old=paf('old_cds.paf')
save(old,'best_CDS_vs_WEW',True)
G['old_cds_covered']=((old.coverage>=.9)&(old.identity>=.95)).reindex(G.index,fill_value=False)
G['peak10_sample']=T.idxmax(axis=1).where(T.max(axis=1)>0)
opposite=pd.concat([paf('NB.'+s+'.paf') for s in 'AB'])
save(opposite,'NB_vs_opposite_genome',True)
# Classify based on individual domain alignments. Overlapping kinase models count once.
seq={}
with open('08_gene_tcar/TdZav_T2T_v2.HC.pep.fa') as f:
    for l in f:
        if l.startswith('>'):gene=l.split()[1].split('=')[1];seq[gene]=''
        else:seq[gene]+=l.strip()
kd=dict(zip('IVLFCMAGTSWYPHEDQNKR',[4.5,4.2,3.8,2.8,2.5,1.9,1.8,-.4,-.7,-.8,-.9,-1.3,-1.6,-3.2,-3.5,-3.5,-3.5,-3.5,-3.9,-4.5]))
arch=[]
for gid,z in domains.groupby('gene_id'):
    z=z.sort_values('start')
    hits=list(z.itertuples())
    nb=[i for i in hits if i.model=='NB-ARC']
    lrr=[i for i in hits if re.fullmatch('LRR_[0-9]+',i.model)]
    kin=[]
    for i in sorted(hits,key=lambda h:-h.score):
        if i.model not in ('Pkinase','PK_Tyr_Ser-Thr') or i.hmm_fraction<.50:continue
        if all(i.end<j.start or i.start>j.end for j in kin):kin.append(i)
    kin.sort(key=lambda h:h.start)
    ext=[i for i in hits if i in lrr or i.model.startswith(('Malectin','Lectin','B_lectin','WAK','LysM','S_locus'))]
    tm=np.nan
    if kin and any(i.end<kin[0].start-19 for i in ext):
        first=min(i.end for i in ext)
        stretch=seq[gid][max(25,first,kin[0].start-161):kin[0].start-1]
        if len(stretch)>=19:tm=max(np.convolve([kd.get(aa,0) for aa in stretch],np.ones(19)/19,'valid'))
    arc=any(i.hmm_fraction>=.5 for i in nb)
    nlr=any(i.hmm_fraction>=.5 and i.end<j.start for i in nb for j in lrr)
    arch.append((gid,bool(nb),arc,nlr,len(kin),len(kin)>=2,bool(kin and 'START' in set(z.model)),tm,tm>=1.6,','.join(f'{i.model}:{i.start}-{i.end}' for i in hits)))
arch=pd.DataFrame(arch,columns='gene_id NB_hit NB50 NLR kinase_domains tandem_kinase kinase_START KD19 RLK_like architecture'.split()).set_index('gene_id')
G=G.join(arch)
for k in ('NB_hit','NB50','NLR','tandem_kinase','kinase_START','RLK_like'):G[k]=G[k].eq(True)
print('protein types',G[['NB_hit','NB50','NLR','tandem_kinase','kinase_START','RLK_like']].sum().to_dict())
classic=read(a/'classics.tsv',header=None,names='reference gene bits pid qcov tcov e'.split())
refs=dict(l.strip().split(' ',1) for l in open(a/'references.txt'))
classic['label']=classic.reference.map(refs)
classic['gene']=classic.gene.str.rsplit('.',n=1).str[0]
classic['rank']=classic.groupby('reference').cumcount()+1
classic['architecture']=classic.gene.map(G.architecture)
classic['family']=np.select([classic.label.str.contains('tandem kinase 1'),classic.label.str.contains('kinase-START'),classic.label.str.contains('Pm41')],['WTK1','WKS1','Pm41'],'other')
save(classic,'named_resistance_homology')
print(classic.loc[classic['rank']==1].drop_duplicates(['gene','family'])[['reference','gene','family','pid','qcov','tcov']].to_string(index=False))
# Retain the terminal event separately from chromosome-end sequence differentials.
edits=read(src/'verified_edits.tsv')
ends=read(d/'ends.tsv')
save(ends,'end_alignments')
ends.to_csv(src/'end_alignments.tsv',sep='\t',index=False)
ta=read(d/'terminal_bridge_audit.tsv')
save(ta,'terminal_bridges')
t=read(next(src.parent.glob('Table2*.tsv')),index_col=0)
zones=[]
for j in edits.itertuples():
    zones.append((j.event,'internal' if j.kind=='gap' else 'junction',j.chr,j.start0,j.end0,j.support))
    if j.kind=='right':zones.append((j.event+'_arm','attached_scaffold',j.chr,j.end0,t.loc[j.chr,'TdZav_v2_bp'],'post_join'))
for j in ends.itertuples():
    if j.delta>=10000 and j.old_tail<=10000:
        start,end=(0,j.delta) if j.side=='left' else (j.new_length-j.delta,j.new_length)
        zones.append((j.chr+'_'+j.side,'end_overhang',j.chr,start,end,'terminal_alignment'))
zones=pd.DataFrame(zones,columns='event region chr start0 end0 support'.split())
links=[]
G['region']=''
for z in zones.itertuples():
    a0,b0=z.start0,z.end0
    local=G[(G.chrom==z.chr)&(G.end>=a0-10000)&(G.start-1<=b0+10000)]
    for gid,p in local.iterrows():
        dist=max(0,a0-p.end,p.start-1-b0)
        direct=p.start-1<b0 and p.end>a0
        links.append([gid,z.event,z.region,z.chr,a0,b0,dist,direct])
        G.loc[gid,'region']+=z.region+','
links=pd.DataFrame(links,columns='gene_id event region chromosome start0 end0 distance_bp intersects'.split())
save(links.join(G.drop(columns='region'),on='gene_id'),'edit_and_end_genes')
zones=zones.join(links.groupby('event').size().rename('within_10kb'),on='event').fillna({'within_10kb':0})
zones.within_10kb=zones.within_10kb.astype(int)
save(zones,'regions')
G['region']=G.region.str.rstrip(',')
G['strict_AB_partner']=G.index.isin(set(D.A)|set(D.B))
G['opposite_hit']=((opposite.coverage>=.7)&(opposite.identity>=.8)).reindex(G.index,fill_value=False).where(G.NB_hit)
G['distal']=G.arm_fraction>=.8
G['cluster']=pd.NA
nb=G[G.NB50].sort_values(['chrom','start'])
k=0
for ch,z in nb.groupby('chrom'):
    for _,u in z.groupby(((z.start-1-z.end.cummax().shift())>50000).cumsum()):
        if len(u)>=2:
            k+=1;G.loc[u.index,'cluster']='NB%03d'%k
N=G[G.NB50]
save(G[G.NB_hit|G.tandem_kinase|G.kinase_START|G.RLK_like|G.index.isin(classic.gene)],'resistance_architectures',True)
save(G[(G.old_state=='no_hit')|((G.old_state!='RBH_same_chr')&~G.old_cds_covered)],'unmatched_candidates',True)
rows=[]
for key,sub in [('HC',G),('Helixer',G[G.track=='Helixer']),('no_old_hit',G[G.old_state=='no_hit']),('no_old_hit_and_weak_CDS',G[(G.old_state=='no_hit')&~G.old_cds_covered]),('all_regions',G[G.region!=''])]+[(key,G.loc[t0.gene_id.unique()]) for key,t0 in links.groupby('region')]+[(key+'_intersect',G.loc[t0.loc[t0.intersects,'gene_id'].unique()]) for key,t0 in links.groupby('region')]:
    rows.append([key,len(sub),sum(sub.max10>=1),sum(sub.max10>=10),sum((sub.max10>=10)&(sub.Tau10>=.8)),sum(sub.track=='Helixer'),sum(sub.old_state=='no_hit'),sum(~sub.old_cds_covered),sum(sub.NB50),sum(sub.NLR)])
for key in zones.region.unique():
    for name in (key,key+'_intersect'):
        if not any(t[0]==name for t in rows):rows.append([name]+[0]*9)
res=pd.DataFrame(rows,columns='set genes TPM1 TPM10 TPM10_Tau08 Helixer no_old_hit weak_old_CDS NB50 NLR'.split())
save(res,'rescue_summary')
print(res.to_string(index=False))
rows=[]
for key,z in list(G.groupby('chrom'))+list(G.groupby('sub')):
    q=z[z.NB50]
    rows.append([key,len(z),int(z.NB_hit.sum()),len(q),int(z.NLR.sum()),q.cluster.nunique(),q.cluster.count(),q.distal.sum(),(q.max10>=1).sum(),(q.max10>=10).sum(),(q.track=='Helixer').sum(),(~q.strict_AB_partner).sum(),(q.opposite_hit==False).sum(),(q.region!='').sum(),q.max9.median(),z.tandem_kinase.sum(),z.kinase_START.sum(),z.RLK_like.sum()])
tab=pd.DataFrame(rows,columns='group genes NB_hit NB50 NLR clusters clustered distal active high Helixer no_dyad no_opposite_hit regions median_max9 tandem_kinase kinase_START RLK_like'.split())
save(tab,'resistance_summary')
print(tab.tail(2).to_string(index=False))
def flips(x):
    x=np.array(x)
    return np.mean(abs(np.array(list(itertools.product([-1,1],repeat=7)))@x)>=abs(x.sum())-1e-9)
ab=tab.set_index('group')
tests=[]
for metric,base in [('NB50','genes'),('NLR','genes'),('clustered','NB50'),('active','NB50'),('distal','NB50'),('no_opposite_hit','NB50'),('tandem_kinase','genes'),('RLK_like','genes')]:
    x,y=ab.loc[['A','B'],metric].tolist();n,m=ab.loc[['A','B'],base].tolist()
    ratio=ab[metric]/ab[base]
    dif=[ratio['chr'+str(i)+'B']-ratio['chr'+str(i)+'A'] for i in range(1,8)]
    test=st.fisher_exact([[y,m-y],[x,n-x]])
    tests.append((metric,base,x/n,y/m,test.statistic,test.pvalue,flips(dif)))
tests=pd.DataFrame(tests,columns='metric denominator A B odds_B_A Fisher_p chromosome_flip_p'.split())
tests['BH_block']=st.false_discovery_control(tests.chromosome_flip_p)
save(tests,'resistance_tests')
print(tests.iloc[:4].round(5).to_string(index=False))
cl=ab.clusters
print('cluster count p',flips([cl[f'chr{i}B']-cl[f'chr{i}A'] for i in range(1,8)]))
def cor(t,u,v,drop=0):
    if u not in t.index or v not in t.index:return np.nan
    x,y=np.log2(1+t.loc[[u,v]].values[:,drop:])
    if x.std()==0 or y.std()==0:return np.nan
    return st.pearsonr(x,y).statistic
pairs=[]
for ch,z in N.groupby('chrom'):
    for i in range(1,len(z)):
        u,v=z.index[i-1:i+1];x,y=z.loc[u],z.loc[v]
        gap=y.start-x.end-1
        if 0<=gap<50000 and x.strand=='-' and y.strand=='+':
            lr=cor(T,u,v)
            pr=cor(P,u,v)
            rankdiff=G.index.get_loc(v)-G.index.get_loc(u)
            pairs.append([ch,u,v,gap,rankdiff-1,x.NLR and y.NLR,x.n_TPM1,y.n_TPM1,lr,cor(T,u,v,1),pr,st.pearsonr(*np.log2(1+P.loc[[u,v]].values)).pvalue if np.isfinite(pr) else np.nan])
pairs=pd.DataFrame(pairs,columns='chr left right gap intervening_HC both_NLR active_left active_right r10 r9 r153 p153'.split())
pairs['q153']=np.nan
valid=pairs.p153.notna()
if valid.any():pairs.loc[valid,'q153']=st.false_discovery_control(pairs.loc[valid,'p153'])
pairs['candidate']=(pairs.r10>.7)&(pairs.intervening_HC==0)&(pairs.active_left>=2)&(pairs.active_right>=2)
pairs['replicated']=pairs.candidate&(pairs.r9>.7)&(pairs.r153>.7)&(pairs.q153<.05)
save(pairs.sort_values('r10',ascending=False),'divergent_NB_pairs')
print('pairs',len(pairs),'r10>.7',sum(pairs.r10>.7),'pass',pairs.candidate.sum(),'strict',sum(pairs.both_NLR & pairs.candidate),'retested',sum(valid & pairs.candidate),'replicated',pairs.replicated.sum())
print(pairs.sort_values('r10',ascending=False).head(3).to_string(index=False))
