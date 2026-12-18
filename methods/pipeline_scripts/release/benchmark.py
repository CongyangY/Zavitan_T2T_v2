"""Build the four tables plus machine-readable plotting data. Run at project root."""
from pathlib import Path
import pandas as pd,numpy as np,re,shutil
w=Path('.release_work/derived')
b=Path('release_repo/benchmarks')
s=b/'source_data'
s.mkdir(parents=True,exist_ok=True)
v='TdZav_T2T_v2'
o='WEW_new_NG2026'
read=pd.read_table
def save(x,name):x.to_csv(s/(name+'.tsv'),index=False,sep='\t',na_rep='NA',float_format='%.9g')
def table(n,name,title,x,note):
    base=b/('Table'+str(n)+'_'+name)
    x=x.fillna('NA')
    x.to_csv(str(base)+'.tsv',sep='\t',index=False)
    with open(str(base)+'.md','w') as f:
        print('# '+title+'\n\n'+note+'\n',file=f)
        for row in [x.columns,['---']*len(x.columns),*x.values]: print('| '+' | '.join(str(t).replace('|','&#124;') for t in row)+' |',file=f)
g=read('08_gene_tcar/'+v+'.HC.fusion_summary.tsv')
m=read('06_qc/ZAVITAN_T2T_BENCHMARK_VS_NG2026.tsv').set_index('metric')
comp=read('06_qc/compleasm_merqury.tsv')
save(comp,'compleasm')
t=read('06_qc/per_chromosome_t2t_comparison.tsv').set_index('chromosome')
chs=t.index
qvs={}; nx=[]; ng=[]; ends=[]; qtab=[]
for label in [v,o]:
    d=w/label
    q=read(d/'chr.qv',header=None,names=['seq','error','total','qv','rate']).set_index('seq').loc[chs]
    errors,total=int(q.error.sum()),int(q.total.sum())
    qvs[label]=(errors,total,-10*np.log10(1-(1-errors/total)**(1/21)))
    qtab.append(q.reset_index().assign(assembly=label))
    t[('v2' if label==v else 'WEW')+'_QV']=q.qv
    gap=read(d/'n_gaps.tsv')
    ng.append(gap.assign(assembly=label))
    ends.append(read(d/'telomeres.tsv').assign(assembly=label))
    lengths=[]
    for k,n,*_ in read(d/'assembly.fai',header=None).values:
        cuts=gap[gap.seq==k].sort_values('start')
        lengths.extend(np.r_[cuts.start,n]-np.r_[0,cuts.end])
    a=np.sort(np.array([int(x) for x in lengths if x>0]))[::-1]
    cum=np.cumsum(a)/a.sum()
    assert a[np.searchsorted(cum,.50)]==int(m.loc['contig_N50',label])
    nx.extend((label,i+1,start,end,n) for i,(start,end,n) in enumerate(zip(np.r_[0,cum[:-1]],cum,a)))
save(pd.concat(qtab),'qv_per_chromosome')
save(pd.concat(ng),'gap_intervals')
save(pd.concat(ends),'telomere_1kb')
save(pd.DataFrame(nx,columns=['assembly','rank','fraction_start','fraction_end','bp']),'contigs')
peaks=read(w/v/'cenh3.tsv')
save(peaks,'CENH3_peaks')
chip,inp=[read(w/(k+'.tsv'),header=None,names=['chr','start0',k]).set_index(['chr','start0'])[k] for k in ('CENH3','input')]
counts=pd.concat([chip,inp],axis=1).fillna(0).reset_index()
counts['ratio']=(counts.CENH3+1)/(counts.input+1)*inp.sum()/chip.sum()
counts=counts[counts.chr.isin(chs)].copy()
counts['pos']=counts.start0//2000000*2000000
bins=read(w/'bins.tsv')
bins['CENH3_mean']=counts.groupby(['chr','pos']).ratio.mean().reindex(pd.MultiIndex.from_frame(bins[['chr','start0']])).values
bins['genes']=g.groupby(['chrom',((g.start+g.end-2)//4000000)*2000000]).size().reindex(pd.MultiIndex.from_frame(bins[['chr','start0']])).fillna(0).astype(int).values
assert bins.genes.sum()==len(g)
save(bins,'landscape_2Mb')
for ch,z in peaks.groupby('chromosome'):
    t.loc[ch,'CENH3_peaks']=' '.join(f'{a}-{b}' for a,b in zip(z.start,z.end))
    t.loc[ch,'CENH3_n']=len(z)
    clusters=[a for _,a in z.groupby(((z.start-z.end.shift())>5000000).cumsum())]
    main=max(clusters,key=lambda a:(a.end-a.start).sum())
    t.loc[ch,'CENH3_main_start0']=main.start.min()
    t.loc[ch,'CENH3_main_end0']=main.end.max()
for k in ('CENH3_main_start0','CENH3_main_end0','CENH3_n'):t[k]=t[k].astype(int)
t['HC_genes']=g.chrom.value_counts()
t['length_change_bp']=t.TdZav_v2_bp-t.WEW_new_bp
t['gaps_removed_net']=t.WEW_new_gaps-t.TdZav_v2_gaps
t['delta_QV']=(t.v2_QV-t.WEW_QV).round(4)
oldend=ends[1].pivot(index='chromosome',columns='end',values='repeat_count')
for side in ['left','right']: t['WEW_'+side+'_nearest_units']=oldend[side]
table(2,'Per_Chromosome_T2T_Telomere_Centromere_QV','Chromosome profiles · 染色体对照',t.reset_index(),
 'Lengths and gap sizes are in bp. The v2 left and right columns are the longest perfect arrays within 5 kb. WEW nearest runs come from the strict end scan, see source_data/telomere_1kb.tsv for the matched comparison. CENH3 peaks are 0-based half-open intervals. Main denotes the cluster with the largest summed peak width after grouping peaks separated by at most 5 Mb. All peaks are retained.')
patch=read(w/'patches.tsv')
audit=read('04_gapclose/verify_patches_hphase_audit.tsv')
assert len(patch)==142 and set(patch.event)==set(audit.loc[audit.decision=='retain','id'])
save(patch,'verified_edits')
save(audit,'dual_technology_audit')
a=read('04_gapclose/patch_depth_audit.tsv')
a=a[(a.seq=='chr1A')&(a.patch==1)].drop_duplicates(['bin_start','bin_end']).sort_values('bin_start')
anchor=int(audit.loc[audit.id=='edit1','start0'].iloc[0])
a=a[(a.bin_start-anchor)%1000==0]
save(a,'chr1A_1kb')
r=patch.assign(hifi=(patch.support=='depth_supported').astype(int),ont=(patch.support=='retain_ont_rescued').astype(int),bp=patch.end0-patch.start0)
stats=r.groupby(['chr','kind','tier']).agg(events=('event','size'),HiFi=('hifi','sum'),ONT=('ont','sum'),polished_interval_bp=('bp','sum')).reset_index()
table(3,'Gap_Closure_DualTech_Audit_Summary','Retained edits · 联合核验',stats,
 'Each row counts retained events, including zero-length joins. One terminal event is separated from internal joins. The count of edits cannot be subtracted from the independent WEW gap count.')
te=Path('07_repeat_cent_telo/HiTE.tbl').read_text()
masked,pct=re.search(r'bases masked:\s+(\d+) bp\s+\(\s+([.\d]+)',te).groups()
tcar=read('08_gene_tcar/tcar_qc.tsv')
save(tcar,'tracks')
data=[]
for line in te.splitlines():
    match=re.match(r'^\s*(.*?)\s+([0-9]+)\s+([0-9]+) bp\s+([.\d]+) %',line)
    if match:
        name,n,bp,pc=match.groups()
        data.append(['RepeatMasker',name.rstrip(':'),int(n),int(bp),pc])
trf=read('07_repeat_cent_telo/TRF_out/Zavitan_T2T_v2.trf_summary.tsv')
regioncounts=read('release_repo/annotation/'+v+'.TRASH_regions.bed.gz',header=None)[0].value_counts()
for row in trf[trf.period_bp=='all'].itertuples():
    sub=bins[bins.chr==row.chrom]
    assert sub.TRF.sum()==row.union_bp
    for lab,n,bp in [('TRF',row.calls,row.union_bp),('TRASH regions',regioncounts[row.chrom],sub.TRASH.sum())]:
        data.append([lab,row.chrom,n,bp,round(100*bp/row.input_bp,4)])
for row in tcar.itertuples():
    for k in ('pre_audit','reconcile_genes','coupled_genes','canonical_B'):
        data.append([row.track,k,getattr(row,k),'NA','NA'])
    data.append([row.track,'retained_in_HC',int(g.track_source.str.startswith(row.track).sum()),'NA','NA'])
table(4,'Annotation_and_Repeat_Breakdown','Annotation and repeats · 注释及重复分类',pd.DataFrame(data,columns=['source','category','count','bp','percent']),
 'RepeatMasker categories are nested. TRASH and TRF use within-method interval unions. Their base totals overlap. T-CAR counts refer to separate processing stages. Only retained_in_HC rows are additive.')
markers=read(w/v/'marey_marker_placements.tsv')
save(markers,'SUNk')
rows=[[k,row.unit,row[v],row[o]] for k,row in m.iterrows() if not k.startswith('Marey.') and not k.endswith('distal_bp')]
p,q=qvs[v],qvs[o]
rows+=[['survey_21mers_absent_14chr','occurrences',p[0],q[0]],['21mer_denominator_14chr','occurrences',p[1],q[1]],['Merqury_QV_14chr','Phred',round(p[2],4),round(q[2],4)],['Merqury_QV_all','Phred',*comp.survey_k21_QV.iloc[:2]],['Compleasm_genome','%',*comp.complete_pct.iloc[:2]],['Merqury_completeness_all','%',*comp.kmer_completeness_pct.iloc[:2]],['retained_internal_edits','events',sum(r.kind=='gap'),'NA'],['retained_terminal_edits','events',sum(r.kind!='gap'),'NA'],['HiFi_supported','edits',r.hifi.sum(),'NA'],['ONT_rescued','edits',r.ont.sum(),'NA'],['RepeatMasker_masked_14chr','bp',masked,'NA'],['RepeatMasker_masked_14chr','%',pct,'NA'],['HC_gene_catalog','genes',len(g),len(read(w/'old_ids.tsv',header=None))],['Compleasm_protein','%',comp.complete_pct.iloc[2],'NA']]
x=pd.DataFrame(rows,columns=['metric','unit',v,o])
x['v2_minus_WEW']=[f'{float(a)-float(b):.8f}'.rstrip('0').rstrip('.') if 'NA' not in (a,b) and name!='HC_gene_catalog' else 'NA' for name,unit,a,b in rows]
table(1,'Global_Quality_Benchmark_v2_vs_NG2026','Assembly and annotation · 全局对照',x,
 'WEW_new is the local chromosome-only comparator. The full v2 build includes unplaced records. A difference in 21-mer occurrences does not count corrected substitutions. HC annotations use different selection rules. NA means a comparable measure was unavailable.')
print('14-chr QV',qvs,'depth bins',len(a),'masked',pct,'TRASH/TRF',bins.TRASH.sum(),bins.TRF.sum())
print(t.groupby(t.index.str[-1])[['WEW_new_gaps','TdZav_v2_gaps','HC_genes']].sum())
