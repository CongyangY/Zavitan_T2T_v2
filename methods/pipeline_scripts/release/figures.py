"""Build vector figures with editable labels and 300 dpi previews from released tables."""
from pathlib import Path
import sys,shutil
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.ticker import MaxNLocator
from scipy.stats import spearmanr
base=Path('release_repo') if Path('release_repo/benchmarks').is_dir() else Path('.')
b=base/'benchmarks'
s=b/'source_data'
r=base/'rnaseq_insights'
read=pd.read_table
t=read(next(b.glob('Table2*.tsv')),index_col=0)
m=read(next(b.glob('Table1*.tsv')),index_col=0)
chs=list(t.index)
pos=np.arange(14)
v='TdZav_T2T_v2';o='WEW_new_NG2026'
old='#8694a7'; teal='#00766F'; cyan='#49ACB1'; blue='#22588F'; ink='#132D41';red='#C34736';gold='#DB8B23';purple='#73569F';grid='#DCE3E7';pale='#F1F6F7'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.labelcolor':ink,'text.color':ink,
    'axes.titleweight':'bold','axes.titlesize':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#A8B6C2',
    'axes.linewidth':.6,'xtick.color':ink,'ytick.color':ink,'xtick.labelsize':8,'ytick.labelsize':8,'xtick.major.width':.5,'ytick.major.width':.5,
    'xtick.major.size':2.5,'ytick.major.size':2.5,'legend.frameon':False,'legend.fontsize':8,'pdf.fonttype':42,'svg.fonttype':'none',
    'savefig.dpi':300,'axes.unicode_minus':False,'lines.solid_capstyle':'round','svg.hashsalt':'TdZav'})
names=['Chromosome_Ideogram_T2T_and_GapClosure_Map','MultiMetric_Assembly_Improvement_Dashboard','Repeat_Centromere_and_Collinearity_Landscape','TCAR_DualBackbone_Gene_Annotation_and_GapRescued_Loci','RNAseq_Subgenome_Asymmetry_Coexpression_and_NLRs']
def title(f,i,name,sub):
    f.text(.055,.956,'0'+str(i),fontsize=13,color=teal,fontweight='bold',va='center')
    f.text(.104,.956,name,fontsize=16,fontweight='bold',va='center')
    f.text(.055,.92,sub,fontsize=9,va='center',color='#475D71')
    f.add_artist(Line2D([.055,.967],[.895,.895],color=grid,lw=.9,transform=f.transFigure))
def label(ax,letter,txt,pad=12):
    ax.set_title(letter+'    '+txt,loc='left',pad=pad)
def finish(f,i,note):
    f.text(.055,.023,note,fontsize=8,color='#475D71')
    f.canvas.draw()
    ren=f.canvas.get_renderer()
    for k in f.findobj(mpl.text.Text):
        if k.get_visible() and k.get_text() and k.get_alpha()!=0:
            q=k.get_window_extent(ren)
            if q.width>0 and (q.x0<-.1 or q.y0<-.1 or q.x1>f.bbox.width+.1 or q.y1>f.bbox.height+.1):print('check bounds',i,k.get_text()[:40])
    for ext in ['png','svg','pdf']:
        p=b/'figures'/('Fig'+str(i)+'_'+names[i-1]+'.'+ext)
        f.savefig(p,facecolor='white')
        if i==5:shutil.copyfile(p,r/p.name)
    if Path('.release_work').is_dir():f.savefig(Path('.release_work')/('fig'+str(i)+'.png'),dpi=95)
    plt.close(f)
def gr(ax,axis='y'):
    ax.grid(axis=axis,color=grid,lw=.55);ax.set_axisbelow(True)
def chaxis(ax):
    ax.set_xticks(pos,[k[3:] for k in chs]);ax.set_xlim(-.7,13.7)
def key(cols,labels):
    return [Patch(facecolor=c,label=l) for c,l in zip(cols,labels)]
def fig1():
    f=plt.figure(figsize=(12,10.8))
    title(f,1,'Chromosome continuity and verified edits','Zavitan  |  Each pair is drawn in its own assembly coordinates. The upper bar is WEW_new and the lower bar is v2.')
    ax=f.add_axes([.095,.106,.69,.682])
    gaps=read(s/'gap_intervals.tsv');e=read(s/'verified_edits.tsv');peaks=read(s/'CENH3_peaks.tsv')
    ax.set(xlim=(-9,890),ylim=(13.53,-.52),xlabel='Physical position (Mb)')
    ax.set_yticks(pos,chs);ax.tick_params(axis='y',length=0,pad=7,labelsize=9)
    ax.set_xticks(range(0,881,100));gr(ax,'x')
    ax.spines['left'].set_visible(False)
    info=f.add_axes([.795,.106,.18,.682]);info.set_xlim(0,1);info.set_ylim(ax.get_ylim());info.axis('off')
    for x,name in [(.16,'Gaps'),(.5,'Left  /  right'),(.85,'Edits')]:
        info.text(x,-.89,name,ha='center',fontsize=8,fontweight='bold')
    for x,name in [(.16,'old → v2'),(.5,'7-bp units'),(.85,'retained')]:
        info.text(x,-.64,name,ha='center',fontsize=7,color='#536878')
    for i,(c,row) in enumerate(t.iterrows()):
        if i%2==0:
            for a0 in (ax,info):a0.axhspan(i-.5,i+.5,color=pale,zorder=-5,lw=0)
        for tag,y,n,color in [(o,i-.15,row.WEW_new_bp,'#C9D2DE'),(v,i+.14,row.TdZav_v2_bp,'#89C9C4')]:
            length=n/1e6
            ax.add_patch(Rectangle((0,y-.071),length,.142,color=color,lw=0))
            z=gaps[(gaps.assembly==tag)&(gaps.seq==c)]
            ax.vlines(z.start/1e6,y-.115,y+.115,color=red,lw=.85,zorder=4)
            if tag==v:
                for a0,b0 in zip([0,length],[row.left_CCCTAAA_units,row.right_TTTAGGG_units]):
                    if b0>=10:ax.scatter(a0,y,s=8+1.25*np.sqrt(b0),color=ink,marker='s',zorder=5,lw=0)
                for z0 in peaks[peaks.chromosome==c].itertuples():
                    ax.add_patch(Rectangle((z0.start/1e6,y-.095),max(1.2,(z0.end-z0.start)/1e6),.19,facecolor=purple,lw=0,zorder=3))
        z=e[e.chr==c]
        for a0,co,mk in [('depth_supported',blue,'o'),('retain_ont_rescued',gold,'^')]:
            zz=z[z.support==a0]
            ax.scatter(.5*(zz.start0+zz.end0)/1e6,np.full(len(zz),i+.345),s=12 if mk=='o' else 19,color=co,marker=mk,edgecolor='white',lw=.24,zorder=5)
        color=teal if row.TdZav_v2_gaps<2 else ink
        if row.TdZav_v2_gaps<2:
            ax.get_yticklabels()[i].set_color(teal);ax.get_yticklabels()[i].set_weight('bold')
            ax.text(length+14,i-.03,'T2T' if row.TdZav_v2_gaps==0 else ('1 gap · right join' if c=='chr5A' else '1 gap'),va='center',color=teal,fontweight='bold',fontsize=8)
        for x,num in [(.16,f'{row.WEW_new_gaps} → {row.TdZav_v2_gaps}'),(.5,f'{row.left_CCCTAAA_units}  /  {row.right_TTTAGGG_units}'),(.85,str(len(z)))]:
            info.text(x,i,num,ha='center',va='center',fontsize=8.5,color=color)
    handles=key(['#C9D2DE','#89C9C4',red,purple,ink],['WEW_new','v2','N-run','CENH3 peak','Telomere'])
    for col,mk,sup,lab in [(blue,'o','depth_supported','HiFi'),(gold,'^','retain_ont_rescued','ONT rescue')]:
        handles.append(Line2D([],[],marker=mk,linestyle='',color=col,ms=5,label=f'{lab}  ({sum(e.support==sup)})'))
    f.legend(handles=handles,loc='upper left',bbox_to_anchor=(.052,.886),ncol=7,columnspacing=1.75,handlelength=1.35,fontsize=8.5)
    f.text(.095,.809,'Physical map',fontsize=10.5,weight='bold')
    finish(f,1,'Caps indicate ≥10 perfect units within 5 kb. Edit markers include one terminal junction. Nearby sites can coincide at this scale.')
def fig2():
    f,ax=plt.subplots(3,2,figsize=(12,11.4))
    f.subplots_adjust(left=.09,right=.964,bottom=.09,top=.83,hspace=.64,wspace=.28)
    title(f,2,'Assembly quality across matched and full sequence sets','Zavitan  |  Separate denominators for 14 chromosomes, the full assembly and the high-confidence proteome')
    a=ax.flat[0];label(a,'A','Chromosome gaps')
    for z,col,off in [('WEW_new_gaps',old,-.19),('TdZav_v2_gaps',teal,.19)]:
        a.bar(pos+off,t[z],.36,color=col,label=('WEW_new' if off<0 else 'v2')+'  '+str(t[z].sum()))
    chaxis(a);gr(a);a.set_ylabel('N-runs');a.set_ylim(0,54);a.legend(ncol=2,loc='upper left',borderaxespad=.25)
    subt=t.groupby(t.index.str[-1])[['WEW_new_gaps','TdZav_v2_gaps']].sum()
    a.text(.98,.92,'   '.join(f'{j}   {row.iloc[0]} → {row.iloc[1]}' for j,row in subt.iterrows()),ha='right',fontsize=8,transform=a.transAxes)
    a=ax.flat[1];label(a,'B','Contig continuity')
    for tag,col in [(o,old),(v,teal)]:
        z=read(s/'contigs.tsv');z=z[z.assembly==tag];val=float(m.loc['contig_N50',tag])/1e6
        a.step(np.r_[z.fraction_start,1]*100,np.r_[z.bp,z.bp.iloc[-1]]/1e6,where='post',c=col,lw=1.7,label=f'{"v2" if tag==v else "WEW_new"}   N50  {val:.2f} Mb')
        a.scatter(50,val,color=col,s=18,zorder=4)
    a.axvline(50,color=ink,lw=.7,ls=':');a.set(xlim=(0,100),ylim=(0,None),ylabel='Contig Nx (Mb)',xlabel='Cumulative contig span (%)');a.legend();gr(a)
    a=ax.flat[2];label(a,'C','Merqury QV on the 14 chromosomes')
    a.vlines(pos,t.WEW_QV,t.v2_QV,color='#94ACBC')
    for lab,k,col,marker in [('WEW_new','WEW_QV',old,'o'),('v2','v2_QV',teal,'D')]:
        q=float(m.loc['Merqury_QV_14chr',o if lab=='WEW_new' else v])
        a.scatter(pos,t[k],s=23,c=col,label=f'{lab}   {q:.2f}',marker=marker,zorder=3)
    chaxis(a);gr(a);a.set_ylim(42,51.8);a.set_ylabel('Phred QV');a.legend(ncol=2,loc='upper left')
    a.text(7.38,43.1,'4B  +%.2f'%t.loc['chr4B','delta_QV'],color=teal,weight='bold',fontsize=8)
    a=ax.flat[3];label(a,'D','Change in anchored repeat span')
    fam=['pSc119.2','GAA_sat','45S_rDNA','5S_rDNA','CentT566','TaiI']
    vals=[float(m.loc[k+'.anchored_bp','v2_minus_WEW'])/1000 for k in fam]
    a.barh(range(len(vals)),vals,color=blue,height=.54);a.set_yticks(range(len(vals)),[x.replace('_',' ') for x in fam]);a.invert_yaxis()
    # Distinguish uppercase I in TaiI from lowercase l at print size.
    a.get_yticklabels()[fam.index('TaiI')].set_fontfamily('DejaVu Serif')
    for i,val in enumerate(vals):a.text(val+30,i,f'{val:,.2f}' if val else '0',va='center',fontsize=8)
    a.set_xticks([0,500,1000,1500,2000,2500]);a.set(xlim=(0,max(vals)*1.27),xlabel='v2 minus WEW_new (kb)');gr(a,'x')
    a=ax.flat[4];label(a,'E','Competitive ONT support at the chr1A join')
    z=read(s/'chr1A_1kb.tsv');j=read(s/'dual_technology_audit.tsv').query("id=='edit1'").iloc[0]
    a.axvspan(0,j.patch_bp/1e3,color=gold,alpha=.17,lw=0)
    x=(z.bin_start+500-j.start0)/1e3
    for col,k,lab in [(blue,'hifi_depth','HiFi'),(gold,'ont_depth','ONT spanning')]:
        a.plot(x,z[k],marker='o',lw=1.4,ms=2.5,color=col,label=lab)
    a.set(xlim=(-20,20),ylabel='Mean depth per kb (×)',xlabel=f'Offset from gap-filled chr1A {int(j.start0):,} (kb)',ylim=(0,None));gr(a);a.legend(loc='upper center',ncol=2,fontsize=7.5)
    a=ax.flat[5];label(a,'F','Compleasm marker recovery')
    z=read(s/'compleasm.tsv')
    x=np.zeros(3)
    for k,col in [('single',blue),('duplicated',teal),('fragmented',gold),('missing',red)]:
        u=z[k]/z.total_markers*100;a.barh(np.arange(3),u,left=x,height=.5,color=col,label=k.capitalize());x+=u
    for i,u in enumerate(z.complete_pct):a.text(102,i,f'{u:.2f}%',fontsize=8,va='center',weight='bold')
    for i,row in z.iterrows():a.text(51,i,f'{100*row["duplicated"]/row.total_markers:.2f}% duplicated',ha='center',va='center',color='white',fontsize=8,weight='bold')
    a.set_yticks(range(3),['v2 full','WEW_new','HC protein']);a.set(xlim=(0,120),ylim=(2.6,-1),xlabel='Poales markers (%)');a.set_xticks([0,25,50,75,100]);a.legend(loc='upper left',ncol=4,columnspacing=.8,handlelength=1,fontsize=7)
    finish(f,2,'Nx includes all supplied records. Full v2 QV includes unplaced sequences. In E, spanning molecules and all HiFi alignments have different sampling denominators.')
def fig3():
    f,axes=plt.subplots(3,3,figsize=(13.4,11.2))
    f.subplots_adjust(left=.073,right=.964,bottom=.106,top=.836,hspace=.69,wspace=.22)
    title(f,3,'Repeats, centromeric enrichment and physical collinearity','Zavitan  |  Tracks use 2-Mb bins. White tails lie beyond the chromosome ends. Each color bar has its own scale.')
    bins=read(s/'landscape_2Mb.tsv')
    tracks=[('Gypsy','Gypsy LTR (%)',75,blue),('Copia','Copia LTR (%)',35,blue),('DNA','DNA transposons (%)',40,blue),('TRASH','TRASH arrays (%)',40,teal),('TRF','TRF arrays (%)',40,teal),('CENH3_mean','CENH3 / input (fold)',4,purple),('genes','HC genes per Mb',22,'#A84638')]
    for j,(k,lab,top,col) in enumerate(tracks):
        ax=axes.flat[j];label(ax,'ABCDEFG'[j],lab,9)
        cmap=LinearSegmentedColormap.from_list(k,['#EFF2F4',col,'#172338'])
        a=np.full((14,440),np.nan)
        for i,ch in enumerate(chs):
            z=bins[bins.chr==ch]
            y=z[k] if j==5 else z[k]*(1e6 if j==6 else 100)/(z.end0-z.start0)
            a[i,:len(z)]=y
        im=ax.imshow(a,aspect='auto',interpolation='nearest',extent=[0,880,13.5,-.5],cmap=cmap,vmin=0,vmax=top)
        ax.hlines(np.arange(.5,14),0,880,colors='white',lw=.56)
        ax.set_yticks(pos,[c[3:] for c in chs],fontsize=7)
        ax.set_xticks([0,200,400,600,800]);ax.set_xlim(0,880);ax.tick_params(length=0)
        cb=f.colorbar(im,cax=ax.inset_axes([.00,-.226,.65,.035]),orientation='horizontal',ticks=[0,top/2,top])
        cb.outline.set_visible(False);cb.ax.tick_params(labelsize=7,length=0,pad=1.5)
        ax.text(.99,-.24,'Position (Mb)',transform=ax.transAxes,ha='right',fontsize=7)
    q=read(s/'SUNk.tsv');q=q[q.status=='same_chr']
    for j,(sg,col) in enumerate([('A',blue),('B',teal)]):
        ax=axes.flat[7+j];label(ax,'HI'[j],f'{sg} genome  ·  SUNk positions',9)
        z=q[q.assembly_seq.str.endswith(sg)]
        for ch,h in z.groupby('assembly_seq'):
            i=int(ch[3])-1
            x=h.marker.str.rsplit('_',n=1).str[-1].astype(float)/1e6
            ax.plot(x,i*920+h.bp/1e6,'.',color=col,ms=1.15,markeredgewidth=0)
        ax.set_yticks(np.arange(7)*920+395,[str(i)+sg for i in range(1,8)],fontsize=7);ax.set_xlim(0,880)
        ax.set_xticks([0,200,400,600,800]);ax.set_ylim(0,6440)
        ax.set_xlabel('WEW_new position (Mb)');ax.hlines(np.arange(1,7)*920,0,880,color=grid,lw=.6)
        ax.text(.02,-.305,f'{len(z):,} same-chromosome placements',transform=ax.transAxes,fontsize=7.5)
    finish(f,3,'H and I show v2 coordinates increasing upwards within each row. These are physical probe positions, not genetic distances. Colors saturate at the labeled maxima.')
def fig4():
    f,axes=plt.subplots(2,2,figsize=(12.6,8.8))
    f.subplots_adjust(left=.125,right=.958,bottom=.11,top=.802,hspace=.57,wspace=.42)
    title(f,4,'Evidence for high-confidence gene models','Zavitan  |  Dual-backbone reconciliation, chromosomal distribution and transcription around edited regions')
    a=axes.flat[0];label(a,'A','T-CAR filtering and fusion')
    z=read(s/'tracks.tsv').set_index('track')
    g=read(r/'gene_profiles.tsv');idx=np.arange(5)
    for track,col,off in [('EviAnn',blue,-.18),('Helixer',teal,.18)]:
        n=[z.loc[track,k] for k in ['pre_audit','reconcile_genes','coupled_genes','canonical_B']]+[sum(g.track==track)]
        a.barh(idx+off,np.array(n)/1e3,.32,color=col,label=track)
        for y,num in enumerate(n):a.text(num/1e3+3,y+off,f'{num:,}',va='center',fontsize=8)
    a.set_yticks(idx,['Input','Reconciled','Coupled','QC tier B','Final HC'])
    a.set(xlim=(0,226),ylim=(4.6,-.59),xlabel='Genes (thousands)');a.legend(loc='lower right');gr(a,'x')
    a=axes.flat[1];label(a,'B','HC density along chromosome arms')
    for tag,col in [('A',blue),('B',teal)]:
        sub=g[g['sub']==tag];edges=np.linspace(0,1,21)
        y=np.histogram(sub.arm_fraction,bins=edges)[0]
        length=t[t.index.str.endswith(tag)].TdZav_v2_bp.sum()
        a.plot((edges[1:]+edges[:-1])/2,y*1e6*20/length,'o-',ms=3.4,color=col,lw=1.6,label=f'{tag}    {len(sub):,} genes')
    a.legend(loc='upper left');a.set(xlim=(0,1),ylim=(0,None),ylabel='HC genes per Mb',xlabel='Relative distance from CENH3 center to terminus')
    gr(a)
    a=axes.flat[2];label(a,'C','Regional transcription support')
    p=read(r/'rescue_summary.tsv').set_index('set').loc[['internal_intersect','internal','junction','attached_scaffold','end_overhang']]
    levels=[p.genes-p.TPM1,p.TPM1-p.TPM10,p.TPM10]
    left=np.zeros(len(p))
    for level,c,txt in zip(levels,[old,cyan,teal],['<1','1 to <10','≥10 TPM']):
        a.barh(range(len(p)),level,left=left,height=.55,color=c,label=txt)
        for j,n in enumerate(level):
            if n>0:a.text(left[j]+n/2,j,int(n),va='center',ha='center',color='white' if c!=cyan else ink,fontsize=8,weight='bold')
        left+=level.to_numpy()
    a.set_yticks(range(len(p)),['Inside internal edit','Internal ±10 kb','Junction ±10 kb','5A attachment','End overhangs'])
    a.set(ylim=(4.65,-1.28),xlim=(0,12.5),xlabel='HC genes by maximum TPM across ten libraries')
    a.set_xticks(range(0,13,2));a.legend(ncol=3,loc='upper left');gr(a,'x')
    a=axes.flat[3];label(a,'D','chr3A right end beyond the WEW alignment')
    genes=read(r/'edit_and_end_genes.tsv').query("region=='end_overhang' and chromosome=='chr3A'").drop_duplicates('gene_id')
    start=genes.start0.iloc[0]/1e6;end=genes.end0.iloc[0]/1e6
    a.axvspan(start,end,color=pale,zorder=-2);a.axvline(start,color=ink,ls=':',lw=1)
    xs=(genes.start+genes.end)/2e6;ys=np.log10(1+genes.max10)
    a.vlines(xs,0,ys,color=teal,lw=1.05);a.scatter(xs,ys,c=np.where(genes.max10>=10,teal,old),ec='white',lw=.45,zorder=4,s=24)
    for i,k,h,sign in [(genes.max10.idxmax(),.45,2.74,'top'),(genes[genes.gene_id.str.endswith('430300')].index[0],.55,2.14,'rlk')]:
        lab=('CCCH-like' if sign=='top' else 'LRR kinase-like')+'   '+str(round(genes.loc[i,'max10']))+' TPM'
        a.annotate(lab,(xs[i],ys[i]),xytext=(start+k,h),fontsize=8,arrowprops={'arrowstyle':'-','color':old,'lw':.8},va='bottom')
    a.set(ylim=(-.08,3.14),xlim=(start-.025,end+.025),xlabel='chr3A position (Mb)',ylabel='Maximum TPM');a.set_yticks([0,np.log10(2),np.log10(11),np.log10(101),np.log10(501)],['0','1','10','100','500'])
    a.ticklabel_format(axis='x',useOffset=False);gr(a)
    finish(f,4,'C uses overlapping region definitions. D shows log-scaled transcript abundance and similarity-based labels. The WEW comparison is limited to its 14 chromosomes.')
def fig5():
    f,axes=plt.subplots(3,2,figsize=(12.9,12.4))
    f.subplots_adjust(left=.122,right=.943,bottom=.087,top=.84,hspace=.6,wspace=.38)
    title(f,5,'Expression asymmetry and immune-receptor candidates','Zavitan  |  Local expression from unique paired fragments and cross-annotation comparison across 153 public libraries')
    a=axes.flat[0];label(a,'A','Expression classes among active dyads')
    z=read(r/'dominance_summary.tsv',index_col=0).iloc[3:13]
    left=np.zeros(10)
    for k,col,lab in [('A_pct',blue,'A ≥2×'),('balanced_pct','#D4DFE3','Balanced'),('B_pct',teal,'B ≥2×')]:
        a.barh(range(len(z)),z[k],left=left,color=col,height=.69,label=lab)
        left+=z[k].to_numpy()
    a.set_yticks(range(len(z)),['Leaf 1','Leaf','Root','Stem','Tassel 1','Tassel 2','Tassel 3','G','J','Y']);a.set(xlim=(0,100),ylim=(9.6,-2.25),xlabel='Eligible pairs (%)')
    a.legend(loc='upper center',ncol=3,borderaxespad=.1)
    a=axes.flat[1];label(a,'B','Local and public A-to-B expression ratios')
    dy=read(r/'syntenic_dyads.tsv')
    p=dy[(dy.mean9_class!=2)&(dy.public_class!=2)].dropna(subset=['public_class'])
    h=a.hexbin(p.log2_A_B,p.public_log2_A_B,extent=(-6,6,-6,6),gridsize=52,mincnt=1,bins='log',cmap='viridis',lw=.05)
    a.axhline(0,lw=.6,color=old,ls=':');a.axvline(0,lw=.6,color=old,ls=':')
    a.set(xlim=(-6,6),ylim=(-6,6),xlabel='Log₂ ratio of local means (9 libraries)',ylabel='Log₂ ratio of public means')
    a.text(.035,.93,'ρ = %.3f   ·   n = %s'%(spearmanr(p.log2_A_B,p.public_log2_A_B).statistic,f'{len(p):,}'),transform=a.transAxes,fontsize=8)
    cb=f.colorbar(h,cax=a.inset_axes([1.02,0,.025,1]));cb.set_label('Pairs',fontsize=8)
    a=axes.flat[2];label(a,'C','Candidate organ-dependent reversal')
    switch=dy[dy.robust].iloc[0];tpm=read(r/'exon_TPM.tsv',index_col=0);u=np.arange(7)
    for k,off,col in [('A',-.19,blue),('B',.19,teal)]:
        z=tpm.loc[switch[k]].iloc[1:8];a.bar(u+off,np.log2(1+z),.36,color=col,label=switch[k].split('.')[-1])
    a.set_xticks(u,['Leaf','Root','Stem','T1','T2','T3','G']);a.set_ylabel('log₂ (1 + TPM)');a.legend(loc='upper left')
    a.axvline(2.5,color=old,lw=.9,ls='--');gr(a);a.text(.02,.65,'Acidic endochitinase-like\nExploratory, q = %.2f'%switch.switch_q,transform=a.transAxes,fontsize=8)
    a=axes.flat[3];label(a,'D','Coexpression module centroids')
    z=read(r/'module_centroids.tsv',index_col=0)
    cmap=LinearSegmentedColormap.from_list('z',[blue,pale,'#B94531'])
    im=a.imshow(z.iloc[:,1:],aspect='auto',cmap=cmap,vmin=-2.5,vmax=2.5,interpolation='nearest')
    a.set_yticks(range(len(z)),[f'{k}   {n:,}' for k,n in zip(z.index,z.genes)],fontsize=7)
    a.set_xticks(range(9),['Leaf','Root','Stem','T1','T2','T3','G','J','Y'])
    a.tick_params(length=0);cb=f.colorbar(im,cax=a.inset_axes([1.02,0,.025,1]),ticks=[-2,-1,0,1,2]);cb.set_label('Mean z-score',fontsize=8)
    a=axes.flat[4];label(a,'E','NB-ARC candidates per chromosome')
    tab=read(r/'resistance_summary.tsv',index_col=0);x=np.arange(1,8)
    for key,off,col in [('A',-.2,blue),('B',.2,teal)]:
        sub=tab.loc[["chr"+str(i)+key for i in x]]
        a.bar(x+off,sub.NB50,.37,color=col,label=f'{key}   {sub.NB50.sum():,}')
        a.bar(x+off,sub.clustered,.37,color='none',edgecolor='white',hatch='////',lw=0)
    a.set(xticks=x,ylim=(0,125),ylabel='Genes',xlabel='Homoeologous chromosome group')
    handles,_=a.get_legend_handles_labels();a.legend(handles=handles+[Patch(facecolor=old,edgecolor='white',hatch='////',label='Clustered')],loc='upper left',ncol=3)
    gr(a)
    a=axes.flat[5];label(a,'F','Divergent chr1B pair in public libraries')
    n=read(r/'divergent_NB_pairs.tsv').query('replicated').iloc[0]
    expr=read(r/'candidate_validation.tsv')
    x,y=np.log2(1+expr[n.left]),np.log2(1+expr[n.right])
    a.scatter(x,y,s=19,color=purple,alpha=.65,lw=.3,ec='white')
    a.set(xlabel=n.left+'   log₂ (1 + TPM)',ylabel=n.right.split('.')[-1]+'   log₂ (1 + TPM)')
    a.text(.04,.90,f'Public r = {n.r153:.3f}   ·   Local r = {n.r10:.3f}',transform=a.transAxes,fontsize=8)
    sens=read(r/'candidate_sensitivity.tsv',index_col=0).loc['both_TPM1']
    a.text(.04,.79,f'Both ≥1 TPM (n = {int(sens.n)})    r = {sens.r:.3f}',transform=a.transAxes,fontsize=8,weight='bold',color=purple)
    a.text(.04,.68,f'←   {n.gap/1000:.1f} kb   →',transform=a.transAxes,fontsize=9,weight='bold')
    gr(a)
    finish(f,5,'T1–T3 denote tassel libraries. G, J and Y follow the sample sheet. Ratios in B use 0.1 TPM offsets and the plot is cropped to ±6. Coexpression does not establish function.')
if __name__=='__main__':
    for n in (list(map(int,sys.argv[1:])) or range(1,6)):globals()['fig'+str(n)]()
