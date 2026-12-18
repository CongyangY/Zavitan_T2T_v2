"""Quantify robustness, preserve denominators and produce inspectable supporting tables."""
from pathlib import Path
import numpy as np,pandas as pd,shutil
from scipy import stats
r=Path('release_repo/rnaseq_insights')
b=Path('release_repo/benchmarks/source_data')
w=Path('.release_work')
def get(k):return pd.read_table(r/(k+'.tsv'))
def save(x,name,index=False):x.to_csv(r/(name+'.tsv'),sep='\t',na_rep='NA',index=index,float_format='%.9g')
P=pd.read_pickle(w/'public.pkl')
pairs=get('divergent_NB_pairs')
p=pairs.loc[pairs.replicated].iloc[0]
c=P.loc[[p.left,p.right]].T.rename_axis('sample')
save(c,'candidate_validation',True)
sub=[]
for k,z in [('all',c),('both_TPM1',c[c.min(axis=1)>=1]),('either_TPM1',c[c.max(axis=1)>=1]),('other_libraries',c[c.max(axis=1)<1])]:
    x,y=np.log2(1+z.values.T)
    if not x.std() or not y.std():
        sub.append([k,len(z),np.nan,np.nan,np.nan,np.nan])
        continue
    a=stats.pearsonr(x,y);j=stats.spearmanr(x,y)
    sub.append([k,len(z),a.statistic,a.pvalue,j.statistic,j.pvalue])
save(pd.DataFrame(sub,columns=['subset','n','r','Pearson_p','rho','Spearman_p']),'candidate_sensitivity')
T=get('exon_TPM').set_index('gene_id')
X=get('CDS_TPM').set_index('gene_id')
A=get('edit_and_end_genes').drop_duplicates('gene_id').set_index('gene_id')
A=A.join(X.max(axis=1).rename('CDS_max')).join((X>=1).sum(axis=1).rename('CDS_active'))
save(A.sort_values('max10',ascending=False),'regional_gene_support',True)
D=get('syntenic_dyads')
S=D.loc[D.robust].iloc[0]
save(P.loc[[S.A,S.B]].T.rename_axis('sample'),'switch_public_TPM',True)
for name in ('TRASH','TRF'):
    folder=Path('07_repeat_cent_telo')/(name+'_out')
    for k in ['chunk_audit','coverage']:shutil.copyfile(folder/(k+'.tsv'),b/(name+'_'+k+'.tsv'))
pol=pd.read_table('05_polish/polish_support_audit.tsv')
pol[pol.seq.str.match('chr[1-7][AB]$')].to_csv(b/'chromosome_polish.tsv',sep='\t',index=False)
z=get('resistance_architectures')
u=z[z.NB50].copy()
u['resistance_homology']=u.description.str.contains(r'resistance|\bRPP\d|\bRGA\d|\bRPM\d|\bNBS|\bNLR',case=False,na=False)
u['downstream_LRR_or_resistance_hit']=u.NLR|u.resistance_homology
save(u[['gene_id','chrom','start','end','track','NB50','NLR','resistance_homology','downstream_LRR_or_resistance_hit','cluster','max10','description']],'NB_support')
tab=u.groupby('sub')[['resistance_homology','downstream_LRR_or_resistance_hit']].sum()
print('immune context',tab.to_dict())
print('local concordance', get('same_library_old_vs_v2').Spearman_TPM.agg(['min','max']).to_dict())
print('regional CDS',A.groupby('region').CDS_max.apply(lambda x:sum(x>=1)).to_dict())
print('read totals',get('sample_QC')[['fragments','assigned_unique','CDS_assigned']].sum().to_dict())
print('switch',S.A,S.B,'public active',S.public_n_A,S.public_n_B,S.public_n_balanced)
# Public agreement rates only for pairs passing both expression filters.
v=D[(D.mean9_class!=2)&D.public_class.isin([-1,0,1])].copy()
v['concordant']=v.mean9_class==v.public_class
save(v.groupby('group').agg(eligible=('A','size'),same_class=('concordant','sum'),prop=('concordant','mean')).reset_index(),'public_concordance')
print('transitions',len(v),v.concordant.sum(),(v.mean9_class*v.public_class==-1).sum())
print('count genomic hits',len(get('best_CDS_vs_WEW')))
# Compare expression classes using only dyads whose two flanks are measured and both members expressed.
for key in ['LTR','DNA']:
    print(key,D[key+'_A'].median(),D[key+'_B'].median())
# Provide display units rather than claiming that mean correlations are independent tests.
g=get('gene_profiles')
print('module labels and annotation rates',g.module.notna().sum(),g.description.notna().sum())
print('assigned on regions',A[A.region=='end_overhang'][['CDS_max','max9']].round(2).to_dict('index'))
print('Public libraries',sum(get('public_dominance').A>get('public_dominance').B))
print('distal counts',g[g.arm_fraction>=.8].groupby('sub').size().to_dict())
print('end pair',c[c.min(axis=1)>=1].index[[0,-1]].tolist())
print('NLR both',sum(pairs.both_NLR))
print('coverage',get('featureCounts_exon_summary').set_index('category').loc['Assigned'].sum())
import itertools
rows=[]
for key,y in list(g.groupby('chrom'))+[('all',g)]:
    n=y[y.gene_id.isin(u.gene_id)]
    count=(n.arm_fraction>=.8).sum()
    others=y[~y.gene_id.isin(u.gene_id)]
    distal=(others.arm_fraction>=.8).sum()
    t=stats.fisher_exact([[count,len(n)-count],[distal,len(others)-distal]])
    rows.append([key,len(n),count,len(others),distal,t.statistic,t.pvalue])
ds=pd.DataFrame(rows,columns='scope NB50 distal_NB other_HC distal_other OR Fisher_p'.split())
save(ds,'distal_NB_tests')
print(ds.tail(1).to_string(index=False),'positive',sum(ds.OR.iloc[:-1]>1))
# Equal chromosome-group weighting for a check against local expansions.
diff=ds.distal_NB/ds.NB50-ds.distal_other/ds.other_HC
v=diff.iloc[:-1].values.reshape(7,2).mean(axis=1)
print('blocked distal',np.mean(np.abs(np.array(list(itertools.product((-1,1),repeat=7)))@v)>=abs(v.sum())-1e-10))
print('full',get('sample_QC').CDS_assigned.sum())
print('correlations',get('dominance_switches').shape[0])
print('public sample marker',get('public_dominance').eligible.min(),get('public_dominance').eligible.max())
# Summary across pairs independent of the long-form TSV.
rr=get('resistance_summary').set_index('group')
print(rr.loc[['A','B']].to_string())
print('region specific',A[A.region=='end_overhang'].query('Tau10>=0.8')[['max10','peak10_sample','description']].to_string())
print('peptide sizes',len(get('legacy_protein_map')))
print('quant support',sum((T>=1).sum(axis=1)>=2),sum((X>=1).any(axis=1)))
