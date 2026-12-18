"""Gene-level quantification, reciprocal mappings, and paired expression tests."""
from pathlib import Path
import pandas as pd, numpy as np, itertools, shutil
from scipy import stats as st
from sklearn.cluster import KMeans
r=Path('release_repo/rnaseq_insights')
src=Path('release_repo/benchmarks/source_data')
w=Path('.release_work')
d=w/'derived'
a=w/'reduced'
read=pd.read_table
def save(x,name,index=False):
    x.to_csv(r/(name+'.tsv'),index=index,sep='\t',na_rep='NA',float_format='%.9g')
def adj(p):
    p=np.asarray(p,float);q=np.full_like(p,np.nan);ok=np.isfinite(p)
    if ok.any():q[ok]=st.false_discovery_control(p[ok])
    return q
def blockp(x):
    x=np.array(x,float)
    perm=np.array(list(itertools.product((-1,1),repeat=len(x))))
    return (abs(perm@x)>=abs(x.sum())-1.e-10).mean()
def rb(forward,reverse,ident):
    f,b=[read(a/(x+'.tsv'),index_col='q') for x in [forward,reverse]]
    for h in [f,b]:
        h['ok']=(h.ntop==1)&(h.pid>=ident)&(h.qcov>=70)&(h.tcov>=70)
    f['reciprocal']=f.ok & (f.t.map(b[b.ok].t)==f.index)
    return f
def as_gene():
    g=read('08_gene_tcar/TdZav_T2T_v2.HC.fusion_summary.tsv',index_col=0).sort_values(['chrom','start'])
    g['track']=g.track_source.str.split('+',regex=False).str[0]
    g['sub']=g.chrom.str[-1]
    g['rank_in_chr']=g.groupby('chrom').cumcount()
    t=read(next(src.parent.glob('Table2*.tsv')),index_col=0)
    center=g.chrom.map((t.CENH3_main_start0+t.CENH3_main_end0)/2)
    pos=(g.start+g.end-1)/2
    g['arm_fraction']=np.where(pos<center,1-pos/center,(pos-center)/(g.chrom.map(t.TdZav_v2_bp)-center))
    fl=read(d/'flanks.tsv',index_col=0)
    for cat in ['LTR','DNA']:
        g[cat]=(fl['up_'+cat]+fl['down_'+cat])/(fl.up_bp+fl.down_bp)
    return g
g=as_gene()
for mode in ('exon','CDS'):
    x=read(a/(mode+'.counts.tsv'),index_col=0)
    assert len(x)==len(g)==58243 and set(x.index)==set(g.index)
    x=x.loc[g.index]
    length=x.pop('length_bp')
    save(x,mode+'_raw_counts',True)
    save(length,mode+'_union_length',True)
    rpm=x.div(length,axis=0)
    t=rpm/rpm.sum()*1e6
    assert np.allclose(t.sum(),1e6)
    save(t,mode+'_TPM',True)
    shutil.copyfile(a/(mode+'.summary.tsv'),r/('featureCounts_'+mode+'_summary.tsv'))
    if mode=='exon':T=t;X=x
    else:C=t
samples=T.columns
qc=read(a/'primary_ends.tsv')
save(qc,'primary_read_ends')
qc=qc.groupby('tissue').sum().drop(columns='end')
qc.insert(0,'sample',samples)
qc['fragments']=(qc.unmapped+qc.NH_1+qc.NH_gt1+qc.NH_missing)//2
qc['aligned_pct']=100*(1-qc.unmapped/(2*qc.fragments))
qc['assigned_unique']=X.sum().values
qc['assigned_pct']=100*qc.assigned_unique/qc.fragments
qc['detected_TPM1']=(T>=1).sum().values
qc['detected_TPM10']=(T>=10).sum().values
qc['CDS_assigned']=read(a/'CDS.counts.tsv')[samples].sum().values
corr=np.log2(1+T).corr()
save(corr,'sample_Pearson_log2TPM',True)
qc['median_r_other']=[corr[c].drop(c).median() for c in samples]
save(qc,'sample_QC',True)
print(qc[['sample','fragments','aligned_pct','assigned_pct','median_r_other']].round(3))
old=read(d/'old_ids.tsv',header=None,names=['old_id','LOC','old_chr','old_start','old_end'],index_col=0)
H=rb('new','old',90).reindex(g.index)
H['state']=np.select([H.t.isna(),H.reciprocal.eq(True)&(H.t.map(old.old_chr)==g.chrom),H.ntop>1],['no_hit','RBH_same_chr','tied_best'],'other_hit')
H['LOC']=H.t.map(old.LOC).where(H.state=='RBH_same_chr')
H['old_chr']=H.t.map(old.old_chr)
assert not H.LOC.dropna().duplicated().any()
save(H.drop(columns='description'),'legacy_protein_map',True)
P=read(w/'WEW_new.HC.featureCounts_output.tpm',index_col=0)
P.columns=[Path(x).stem for x in P.columns]
public=['ERR'+str(i) for i in range(1950207,1950360)]
assert P.columns.tolist()==public+list(samples) and not P.index.duplicated().any() and set(P.index)==set(old.LOC)
P=P.loc[H.LOC.dropna()].set_axis(H.LOC.dropna().index)
assert np.isfinite(P.to_numpy()).all() and (P>=0).all().all()
print('legacy',H.state.value_counts().to_dict(),'public',P.shape)
save(pd.DataFrame({'sample':samples,'mapped_genes':len(P),'Spearman_TPM':[T.loc[P.index,c].corr(P[c],method='spearman') for c in samples]}),'same_library_old_vs_v2')
P[public].to_pickle(w/'public.pkl')
# Reciprocal top protein genes, never break ties. Require two flanking anchors with consistent order.
R=rb('ab','ba',50)
D=R[R.reciprocal].reset_index().rename(columns={'q':'A','t':'B'})
D=D[D.A.map(g.chrom).str[3]==D.B.map(g.chrom).str[3]].copy()
D['group']=D.A.map(g.chrom).str[3]
D['rankA']=D.A.map(g.rank_in_chr);D['rankB']=D.B.map(g.rank_in_chr)
blocks=[]
for group,y in D.groupby('group'):
    y=y.sort_values('rankA').copy()
    X1,Y1=y.rankA.values,y.rankB.values
    z=[]
    for i,(x,y0) in enumerate(zip(X1,Y1)):
        deltaX=X1-x;deltaY=Y1-y0
        near=(abs(deltaX)<=15)&(abs(deltaY)<=15)
        counts=[int(np.sum(near & (u*deltaX>0)&(v*deltaY>0))) for u,v in [(-1,-1),(1,1),(-1,1),(1,-1)]]
        m,n,p,q=counts
        z.append((m+n,p+q,'+' if m*n>0 and m+n>p+q else '-' if p*q>0 and p+q>m+n else '.'))
    y[['forward','reverse','order']]=z
    blocks.append(y)
D=pd.concat(blocks)
print('same chr RBH',len(D),D.order.value_counts().to_dict())
D=D.loc[D.order!='.', ['A','B','group','bits','pid','qcov','tcov','rankA','rankB','forward','reverse','order']].reset_index(drop=True)
assert D.A.is_unique and D.B.is_unique
for k in ['arm_fraction','LTR','DNA']:
    D[k+'_A']=D.A.map(g[k]);D[k+'_B']=D.B.map(g[k])
D['zone']=np.select([(D.arm_fraction_A<=.2)&(D.arm_fraction_B<=.2),(D.arm_fraction_A>=.8)&(D.arm_fraction_B>=.8)],['proximal','distal'],'middle_or_mixed')
def classes(A,B):
    return np.select([np.maximum(A,B)<1,A>=2*B,B>=2*A],[2,1,-1],0).astype('i1')
def ratio(A,B):return np.log2((A+.1)/(B+.1))
def summary(name,call,groups):
    a,b,m=(int(np.sum(call==k)) for k in (1,-1,0))
    n=a+b+m
    counts=[np.sum(np.where(call==2,0,call)[groups==str(i)]) for i in range(1,8)]
    return [name,n,a,b,m,100*a/n,100*b/n,100*m/n,st.binomtest(a,a+b).pvalue,blockp(counts)]
A,B=[T.loc[D[k]].to_numpy() for k in 'AB']
ca,cb=[C.loc[D[k]].to_numpy() for k in 'AB']
calls=classes(A,B)
global_call=classes(A[:,1:].mean(1),B[:,1:].mean(1))
fold=ratio(A[:,1:].mean(1),B[:,1:].mean(1))
D['mean9_class']=global_call; D['log2_A_B']=fold
D['median_abs_log2']=np.ma.median(np.ma.masked_where(calls[:,1:]==2,abs(ratio(A[:,1:],B[:,1:]))),axis=1).filled(np.nan)
groups=D.group.to_numpy()
results=[summary('mean9',global_call,groups),summary('mean10',classes(A.mean(1),B.mean(1)),groups),summary('CDS_mean9',classes(ca[:,1:].mean(1),cb[:,1:].mean(1)),groups)]
for j,name in enumerate(samples):
    results.append(summary(name,calls[:,j],groups))
    D[name]=calls[:,j]
eligible=D.A.isin(P.index)&D.B.isin(P.index)
x,y=[P.loc[D.loc[eligible,k],public].to_numpy() for k in 'AB']
PC=classes(x,y); pub=classes(x.mean(1),y.mean(1))
results+=[summary('matched_local_mean9',global_call[eligible],groups[eligible]),summary('public_mean153',pub,groups[eligible])]
cols=['sample','eligible','A','B','balanced','A_pct','B_pct','balanced_pct','binomial_p','chromosome_flip_p']
totals=pd.DataFrame(results,columns=cols)
totals['BH']=adj(totals.binomial_p)
save(totals,'dominance_summary')
print(totals.iloc[[0,1,2,-2,-1],:].round(6).to_string(index=False))
pvals=pd.DataFrame([summary(name,PC[:,j],groups[eligible]) for j,name in enumerate(public)],columns=cols)
pvals['BH']=adj(pvals.binomial_p)
save(pvals,'public_dominance')
D.loc[eligible,'public_class']=pub
for j,k in [(1,'A'),(-1,'B'),(0,'balanced')]: D.loc[eligible,'public_n_'+k]=(PC==j).sum(1)
D.loc[eligible,'public_log2_A_B']=ratio(x.mean(1),y.mean(1))
valid=eligible&(global_call!=2)&(D.public_class!=2)
print('public overlap',valid.sum(),'rho',D.loc[valid,'log2_A_B'].corr(D.loc[valid,'public_log2_A_B'],method='spearman'))
save(pd.crosstab(D.loc[eligible,'mean9_class'],D.loc[eligible,'public_class']),'public_transition',True)
# Exact label partitions are exploratory with distinct organs, not biological replicates.
def switch(a0,b0,veg,repro):
    c=classes(a0,b0)
    aa,bb=c[:,veg],c[:,repro]
    pos=(aa==1).sum(1)>=np.ceil(len(veg)*2/3)
    neg=(aa==-1).sum(1)>=np.ceil(len(veg)*2/3)
    strict1=(aa==1).all(1)&(bb==-1).all(1)
    strict2=(aa==-1).all(1)&(bb==1).all(1)
    ab=pos&~(aa==-1).any(1)&((bb==-1).sum(1)>=np.ceil(len(repro)*2/3))&~(bb==1).any(1)
    ba=neg&~(aa==1).any(1)&((bb==1).sum(1)>=np.ceil(len(repro)*2/3))&~(bb==-1).any(1)
    return ab.astype(int)-ba.astype(int),strict1|strict2
D['switch'],D['all7']=switch(A,B,[1,2,3],[4,5,6,7])
D['with_leaf1']=switch(A,B,[0,1,2,3],[4,5,6,7])[0]
D['without_G']=switch(A,B,[1,2,3],[4,5,6])[0]
D['CDS_switch']=switch(ca,cb,[1,2,3],[4,5,6,7])[0]
F=ratio(A[:,1:8],B[:,1:8])
D['veg_median']=np.median(F[:,:3],axis=1);D['repr_median']=np.median(F[:,3:],axis=1)
observed=abs(F[:,:3].mean(1)-F[:,3:].mean(1))
exceed=np.zeros(len(F))
for j in itertools.combinations(range(7),3):
    mask=np.isin(range(7),j)
    exceed+=abs(F[:,mask].mean(1)-F[:,~mask].mean(1))>=observed-1e-12
D['switch_p']=exceed/35
D['switch_q']=adj(D.switch_p)
D['robust']=(D.switch!=0)&(D.switch==D.with_leaf1)&(D.switch==D.without_G)&(D.switch==D.CDS_switch)
ann=read(a/'annotation.tsv',index_col=0)
ann=ann[(ann.qcov>=50)&(ann.tcov>=50)&(ann.pid>=30)]
for k in 'AB':D['annotation_'+k]=D[k].map(ann.description)
save(D,'syntenic_dyads')
save(D[D.switch!=0].sort_values(['robust','all7'],ascending=False),'dominance_switches')
print('switches',D.switch.value_counts().to_dict(),'robust',D.robust.sum(),'all7',D.all7.sum(),'min q',D.switch_q.min())
sp=D[D.median_abs_log2.notna()].copy()
stats=[]
for k in ['LTR','DNA']:
    for sig in ['absolute','signed']:
        dx=sp[k+'_A']-sp[k+'_B'];dy=sp.log2_A_B
        if sig=='absolute':dx=abs(dx);dy=sp.median_abs_log2
        q=st.spearmanr(dx,dy)
        vals=[st.spearmanr(dx[sp.group==i],dy[sp.group==i]).statistic for i in sorted(sp.group.unique())]
        stats.append([k,sig,len(sp),q.statistic,q.pvalue,blockp(vals),*vals])
loc=sp.groupby(['group','zone']).median_abs_log2.median().unstack()
diff=loc.distal-loc.proximal
a1=sp.loc[sp.zone=='distal','median_abs_log2'];b1=sp.loc[sp.zone=='proximal','median_abs_log2']
stats.append(['distal_minus_proximal','median',len(a1)+len(b1),a1.median()-b1.median(),st.mannwhitneyu(a1,b1).pvalue,blockp(diff),*diff])
spatial=pd.DataFrame(stats,columns=['metric','mode','n','effect','unblocked_p','block_p',*['group'+str(i) for i in range(1,8)]])
spatial['block_BH']=adj(spatial.block_p)
save(spatial,'spatial_effects')
save(sp.groupby('zone').median_abs_log2.agg(['size','median','mean']),'zone_summary',True)
print(spatial.iloc[:,:6].round(5))
# Coexpression, centered log-TPM. Exclude leaf1 from primary pattern assignment.
tau=lambda z:(1-z.div(z.max(axis=1).replace(0,np.nan),axis=0)).sum(axis=1,min_count=1)/(z.shape[1]-1)
active=T.iloc[:,1:].max(axis=1)>=1
Z=np.log2(T.loc[active].iloc[:,1:]+1)
Z=Z.sub(Z.mean(axis=1),axis=0).div(Z.std(axis=1),axis=0).fillna(0)
K=KMeans(12,n_init=20,random_state=14).fit(Z)
centers=pd.DataFrame(K.cluster_centers_,columns=Z.columns)
order=np.argsort(centers.to_numpy().argmax(axis=1),kind='stable')
labels={i:f'M{j+1:02d}' for j,i in enumerate(order)}
m=g[['chrom','start','end','strand','sub','track','arm_fraction']].copy()
m['Tau10']=tau(T);m['Tau9']=tau(T.iloc[:,1:])
m['peak9']=T.iloc[:,1:].idxmax(axis=1).where(active)
m['max10']=T.max(axis=1);m['max9']=T.iloc[:,1:].max(axis=1)
m['n_TPM1']=(T>=1).sum(axis=1)
m.loc[active,'module']=[labels[k] for k in K.labels_]
m['hit']=ann.t;m['description']=ann.description
m['old_state']=H.state;m['LOC']=H.LOC
save(m,'gene_profiles',True)
centers=centers.loc[order].rename(index=labels);centers.index.name='module'
centers.insert(0,'genes',m.module.value_counts())
save(centers,'module_centroids',True)
print('active',active.sum(),(m.max10>=1).sum(),'Tau9>=.8',((m.Tau9>=.8)&active).sum())
# Functional over-representation using local Swiss-Prot description keywords.
terms={'photosynthesis':'photosystem|photosynthe|chlorophyll|light.harvesting|rubisco','ribosome':'ribosom','transcription':'transcription|MADS.box|homeobox','transport':'transporter|channel|permease','cell_wall':'cell wall|cellulose|pectin|expansin|xyloglucan','storage':'globulin|gliadin|glutenin|starch|seed storage|oleosin','meiosis_flower':'meio|flower|floral|anther|pollen|sporogenesis','kinase':'kinase','defense':'resistance|defensin|pathogenesis|chitinase|immune','metabolism':'synthase|dehydrogenase|reductase|transferase','oxidative':'peroxidase|oxidase|catalase','P450':'cytochrome P450','ubiquitin':'ubiquitin|proteasome','RNA':'RNA.binding|RNA helicase|splicing'}
enrich=[]
for lab in [*centers.index,'switch','robust']:
    if lab in centers.index:
        bg=m[active & m.description.notna()];sel=bg.module==lab;desc=bg.description
    else:
        bg=D[D.annotation_A.notna()|D.annotation_B.notna()];sel=bg.robust if lab=='robust' else bg.switch!=0;desc=bg.annotation_A.fillna('')+' '+bg.annotation_B.fillna('')
    for term,pat in terms.items():
        ii=desc.str.contains(pat,case=False)
        u=int((sel & ii).sum());n=int(sel.sum());v=int(ii.sum());N=len(bg)
        test=st.fisher_exact([[u,n-u],[v-u,N-v-n+u]],alternative='greater')
        enrich.append([lab,term,pat,u,n,v,N,test.statistic,test.pvalue])
en=pd.DataFrame(enrich,columns=['set','term','pattern','hits','annotated','bg_hits','background','OR','p'])
en['q']=adj(en.p)
save(en,'keyword_enrichment')
