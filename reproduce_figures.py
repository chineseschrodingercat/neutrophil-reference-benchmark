from pathlib import Path
import json,hashlib,string
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,Rectangle,Circle,Ellipse,PathPatch,FancyArrowPatch
from matplotlib.path import Path as MPath
from matplotlib.transforms import Bbox

import os,shutil
REPO=Path(__file__).resolve().parent
P=Path(os.environ.get('P003_FIGURE_OUTPUT',str(REPO/'results'))).resolve()
P.mkdir(parents=True,exist_ok=True)
S=REPO/'figure_inputs/sources';F=P/'figures';O=P/'source_data'
O.mkdir(parents=True,exist_ok=True)
shutil.copy2(REPO/'figure_inputs/statistical_annotations.tsv',O/'statistical_annotations.tsv')
for f in [F,O,P/'audit']:f.mkdir(exist_ok=True)
try:
 ARIAL=font_manager.findfont(font_manager.FontProperties(family='Arial'),fallback_to_default=False)
 FONT_FAMILY='Arial'
except ValueError:
 ARIAL=font_manager.findfont(font_manager.FontProperties(family='DejaVu Sans'))
 FONT_FAMILY='DejaVu Sans'
plt.rcParams.update({'font.family':FONT_FAMILY,'font.size':9,'font.weight':'bold','axes.labelweight':'bold','axes.titleweight':'bold',
 'axes.labelsize':9.2,'axes.titlesize':10,'axes.linewidth':1.25,'xtick.labelsize':8.3,'ytick.labelsize':8.3,
 'xtick.major.width':1.1,'ytick.major.width':1.1,'xtick.major.size':3.5,'ytick.major.size':3.5,
 'axes.grid':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'P003-main-20260919'})
M=['CellTypist_Low','CellTypist_High','M4_anchor','SingleR_pruned']
LABEL={'CellTypist_Low':'CT Low','CellTypist_High':'CT High','M4_anchor':'M4','SingleR_pruned':'SingleR','SingleR_raw':'SingleR unpruned','Author_annotation':'Source labels'}
C={'CellTypist_Low':'#2271B2','CellTypist_High':'#7854A8','M4_anchor':'#D55E00','SingleR_pruned':'#008A6C','Author_annotation':'#505050'}
MK={'CellTypist_Low':'o','CellTypist_High':'s','M4_anchor':'^','SingleR_pruned':'D','Author_annotation':'x'}
PC={'positive':'#008A6C','negative':'#2271B2','unknown':'#B9BEC3'}
BC={'same':'#008A6C','cross':'#687580'}
RNG=np.random.default_rng(190919);AUDIT=[];PANELS=[]
STATS=pd.read_csv(O/'statistical_annotations.tsv',sep='\t').set_index('test_id')

def significance(ax,x1,x2,y,height,test_id):
 """An actual paired test, drawn as a downward bracket inside this panel."""
 result=STATS.loc[test_id]
 ax.plot([x1,x1,x2,x2],[y-height,y,y,y-height],c='#20252A',lw=.9,clip_on=True)
 ax.text((x1+x2)/2,y+height*.16,result.annotation,ha='center',va='bottom',fontsize=10.2,weight='bold')
 if not hasattr(ax,'_stat_tests'):ax._stat_tests=[]
 ax._stat_tests.append({'test_id':test_id,'p_Holm':float(result.p_Holm),'annotation':result.annotation})
def table(name):return pd.read_csv(S/('p14_'+name),sep='\t')
def source(d,name,desc):
 out=O/(name+'.tsv');d.to_csv(out,sep='\t',index=False)
 PANELS.append({'file':out.name,'rows':len(d),'description':desc,'sha256':hashlib.sha256(out.read_bytes()).hexdigest()})
def style(ax,letter,title):
 ax.grid(False,which='both')
 for sp in ax.spines.values():sp.set_visible(True);sp.set_linewidth(1.25);sp.set_color('#20252A')
 ax.set_title(title,loc='left',pad=8)
 ax.text(-.125,1.115,letter.lower(),transform=ax.transAxes,fontsize=15,weight='bold',va='top',ha='left',clip_on=False)
def method_handles(methods=M):
 return [Line2D([],[],ls='',marker=MK[m],color=C[m],markersize=5,label=LABEL[m]) for m in methods]
def _collision_count(ax,bb):
 """Check actual data marks, paths, patches and in-frame annotations in display coordinates."""
 n=0
 for col in ax.collections:
  if not col.get_visible():continue
  off=np.asarray(col.get_offsets(),dtype=float)
  if off.ndim==2 and off.shape[1]==2 and len(off):
   pts=col.get_offset_transform().transform(off);sizes=col.get_sizes() if hasattr(col,'get_sizes') else []
   radius=(np.sqrt(max(sizes))*.5*ax.figure.dpi/72+1.3) if len(sizes) else 2
   hit=(pts[:,0]>=bb.x0-radius)&(pts[:,0]<=bb.x1+radius)&(pts[:,1]>=bb.y0-radius)&(pts[:,1]<=bb.y1+radius)
   n+=int(hit.sum())
 for line in ax.lines:
  if line.get_visible():
   path=line.get_transform().transform_path(line.get_path())
   if path.intersects_bbox(bb.expanded(1.025,1.025),filled=False):n+=1
 for patch in ax.patches:
  if patch.get_visible() and patch.get_transform().transform_path(patch.get_path()).intersects_bbox(bb,filled=True):n+=1
 for text in ax.texts:
  if text.get_visible():
   tb=text.get_window_extent(ax.figure.canvas.get_renderer())
   # Outside titles/panel letters do not count as plot data.
   if ax.bbox.contains(*tb.get_points().mean(axis=0)) and tb.overlaps(bb):n+=1
 return n
def key(ax,handles,locs=('upper left','upper right','lower left','lower right'),ncol=1,fontsize=8.4):
 """No shared legends: find an empty position within this subplot."""
 best=None
 for attempt in range(4):
  for loc in locs:
   old=ax.get_legend()
   if old:old.remove()
   leg=ax.legend(handles=handles,loc=loc,ncol=ncol,frameon=False,fontsize=fontsize,
       handlelength=1.25,handletextpad=.45,columnspacing=.85,labelspacing=.35,borderaxespad=.65)
   ax.figure.canvas.draw();bb=leg.get_window_extent(ax.figure.canvas.get_renderer())
   inner=ax.bbox.padded(-2)
   inside=inner.contains(bb.x0,bb.y0) and inner.contains(bb.x1,bb.y1)
   n=_collision_count(ax,bb)
   if inside and n==0:
    ax._legend_qa={'location':loc,'ncol':ncol,'collisions':0,'inside':True};return leg
   best=(inside,n,loc)
  # Reserve a genuine blank strip above the observations instead of covering data.
  low,high=ax.get_ylim();ax.set_ylim(low,high+(high-low)*.21)
 raise RuntimeError(f'No safe in-frame legend: {ax.get_title()}: {best}')
def save(fig,name):
 fig.canvas.draw();rows=[]
 for i,ax in enumerate(fig.axes):
  ax.grid(False,which='both');leg=ax.get_legend()
  if leg:
   bb=leg.get_window_extent(fig.canvas.get_renderer());inside=ax.bbox.padded(-1).contains(bb.x0,bb.y0) and ax.bbox.padded(-1).contains(bb.x1,bb.y1)
   collisions=_collision_count(ax,bb);assert inside and collisions==0,(name,i,inside,collisions)
  else:inside=None;collisions=None
  rows.append({'panel_index':i,'axes_width_mm':ax.get_position().width*fig.get_figwidth()*25.4,
       'axes_height_mm':ax.get_position().height*fig.get_figheight()*25.4,
       'legend_present':bool(leg),'legend_inside_frame':None if inside is None else bool(inside),'legend_data_collisions':collisions,
       'visible_spines':sum(s.get_visible() for s in ax.spines.values()),
       'gridlines_visible':sum(l.get_visible() for l in ax.get_xgridlines()+ax.get_ygridlines()),
       'statistical_annotations':getattr(ax,'_stat_tests',[])})
 for ext in ['svg','pdf','png']:fig.savefig(F/(name+'.'+ext),dpi=300,facecolor='white')
 AUDIT.append({'figure':name,'width_mm':fig.get_figwidth()*25.4,'height_mm':fig.get_figheight()*25.4,'Arial':ARIAL,'panels':rows})
 plt.close(fig)

def fig1():
 fig,axes=plt.subplots(3,2,figsize=(180/25.4,235/25.4))
 fig.subplots_adjust(left=.115,right=.977,top=.947,bottom=.069,wspace=.41,hspace=.57)
 a,b,c,d,e,f=axes.ravel()
 cov=pd.read_csv(S/'reference_coverage.tsv',sep='\t').sort_values(['dataset','sample'])
 # Put whole blood first and tissue second; preserve every sample.
 cov=pd.concat([cov[cov.dataset=='kwok'],cov[cov.dataset=='plaque']])
 x=np.r_[np.arange(48),np.arange(6)+50];base=np.zeros(len(cov))
 for label in ['positive','negative','unknown']:
  values=100*cov[label].to_numpy()/cov.n.to_numpy()
  a.bar(x,values,bottom=base,color=PC[label],width=.9,linewidth=0);base+=values
 a.set_xticks([23.5,52.5],['Kwok\n48 samples','Plaque\n6 samples']);a.set_xlim(-1,56);a.set_ylim(0,153)
 a.set_yticks([0,25,50,75,100]);a.set_ylabel('Provided cells (%)');style(a,'A','Protein-reference coverage')
 key(a,[Patch(facecolor=PC[t],label=l) for t,l in [('positive','Protein positive'),('negative','Protein negative'),('unknown','Unadjudicated')]],ncol=1)
 source(cov,'Figure1_A','All 54 protein reference partitions; every provided cell remains in the denominator.')
 qc=table('QC_by_sample.tsv')
 for i,ds in enumerate(['hatje','kwok','abc','plaque']):
  z=qc[qc.dataset==ds]
  for j,(domain,color,mark) in enumerate([('frozen_QC','#008A6C','o'),('P12_relaxed_QC','#D55E00','s')]):
   xx=i+(j-.5)*.26+RNG.uniform(-.055,.055,len(z))
   b.scatter(xx,100*z[domain]/z.provided,s=15,c=color,marker=mark,alpha=.75,edgecolors='white',lw=.3)
 b.set_xticks(range(4),['Hatje','Kwok','ABC','Plaque'],rotation=20,ha='right');b.set_xlim(-.5,3.5);b.set_ylim(-5,137)
 b.set_yticks([0,25,50,75,100]);b.set_ylabel('Provided cells retained (%)');style(b,'B','Fixed QC choices')
 key(b,[Line2D([],[],ls='',marker=mark,c=col,markersize=5,label=lab) for mark,col,lab in [('o','#008A6C','Frozen QC'),('s','#D55E00','Alternative QC')]])
 source(qc,'Figure1_B','All 99 computational partitions; no extra biological replicates inferred from partition count.')
 protein_rows=[]
 for ax,sid,letter,title in zip([c,d,e,f],['S066','S066_CONV','S090','S090_CONV'],'CDEF',
        ['S066 acute','S066 recovery','S090 acute','S090 recovery']):
  z=pd.read_csv(S/f'protein_{sid}.tsv.gz',sep='\t')
  for lab in ['unknown','negative','positive']:
   sub=z[z.protein_reference==lab]
   ax.scatter(np.log10(1+sub.ADT_CD15),np.log10(1+sub.ADT_CD16),c=PC[lab],s=2.5,alpha=.5,lw=0,rasterized=False)
  ax.set_xlabel('CD15\nlog10(1 + count)',labelpad=3);ax.set_ylabel('CD16\nlog10(1 + count)',labelpad=3)
  ax.set_xlim(-.08,4.6);ax.set_ylim(-.08,3.4);ax.set_xticks([0,1,2,3,4]);ax.set_yticks([0,1,2,3]);style(ax,letter,title)
  key(ax,[Line2D([],[],ls='',marker='o',c=PC[t],markersize=4,label=l) for t,l in [('positive','Positive'),('negative','Negative'),('unknown','Unadjudicated')]],locs=('lower right',),ncol=1)
  protein_rows.append(z[['barcode','sample','protein_reference','ADT_CD15','ADT_CD16']])
 source(pd.concat(protein_rows),'Figure1_CDEF','Measured raw antibody counts in two illustrative pairs; all displayed cells, no subsampling.')
 save(fig,'Figure_1_References_and_QC')

def fig2():
 fig,ax=plt.subplots(2,2,figsize=(180/25.4,191/25.4))
 fig.subplots_adjust(left=.115,right=.977,top=.935,bottom=.098,wspace=.43,hspace=.57)
 a,b,c,d=ax.ravel()
 old=pd.read_csv(S/'p12_method_comparison_by_library.tsv',sep='\t')
 old=old[(old.study=='GSE188288')&(old.preparation=='Neut')&(old.stratum=='frozen_QC')&old.method.isin(M)]
 for i,m in enumerate(M):
  z=old[old.method==m].sort_values('donor');y=100*z.fraction
  a.scatter(i+np.linspace(-.1,.1,len(z)),y,c=C[m],marker=MK[m],s=25,edgecolors='white',lw=.4)
  a.plot([i-.2,i+.2],[y.median()]*2,c='black',lw=1.8)
 a.set_xticks(range(4),[LABEL[m] for m in M],rotation=30,ha='right');a.set_xlim(-.45,3.45);a.set_ylim(-4,105)
 a.set_ylabel('Neutrophil calls (%)');style(a,'A','Seven enriched libraries');key(a,method_handles())
 source(old,'Figure2_A','Seven purified-library donors, frozen-QC calling rate; not cell-level reference sensitivity.')
 depth=pd.read_csv(S/'p12_depth_by_library.tsv',sep='\t')
 depth=depth[(depth.study=='GSE188288')&(depth.preparation=='Neut')&depth.method.isin(M)].copy()
 order=[1.,.5,.25]
 for m in M:
  z=depth[depth.method==m]
  for donor,g in z.groupby('donor'):
   v=g.set_index('molecule_fraction').reindex(order)
   b.plot(range(3),100*v.unconditional_fraction_original_qc,c=C[m],lw=.7,alpha=.25)
  med=z.groupby('molecule_fraction').unconditional_fraction_original_qc.median().reindex(order)
  b.plot(range(3),100*med,c=C[m],marker=MK[m],lw=2,ms=4)
 b.set_xticks(range(3),['100%','50%','25%']);b.set_xlabel('Molecules retained');b.set_xlim(-.12,2.2);b.set_ylim(-4,105)
 b.set_ylabel('Original QC cells called (%)');style(b,'B','Within-donor depth stress');key(b,method_handles(),locs=('upper right','upper left'),ncol=1)
 source(depth,'Figure2_B','Seven donors, one technical thinning per depth; denominator is original full-depth frozen-QC cell set.')
 met=table('protein_method_metrics_by_sample.tsv');z=met[(met.dataset=='kwok')&(met.domain=='frozen_QC')&met.method.isin(M)]
 donor=z.groupby(['donor','method'],as_index=False).agg(recovery=('sensitivity_end_to_end','mean'),FPR=('FPR_conditional_QC','mean'))
 for axis,value in [(c,'recovery'),(d,'FPR')]:
  for i,m in enumerate(M):
   v=100*donor.loc[donor.method==m,value];xx=i+RNG.uniform(-.11,.11,len(v))
   axis.scatter(xx,v,c=C[m],marker=MK[m],s=19,alpha=.72,edgecolors='white',lw=.35)
   axis.plot([i-.21,i+.21],[v.mean()]*2,c='black',lw=1.8)
  axis.set_xticks(range(4),[LABEL[m] for m in M],rotation=30,ha='right');axis.set_xlim(-.45,3.45)
 c.set_ylim(-4,132);c.set_yticks([0,25,50,75,100]);c.set_ylabel('Protein-positive recovery (%)');style(c,'C','Protein reference: 39 people')
 d.set_ylim(-.08,6.05);d.set_yticks([0,1,2,3,4]);d.set_ylabel('Negative-control FPR (%)');style(d,'D','Negative reference: 34 people')
 for i,other in enumerate(M[:3]):
  significance(c,i,3,122-i*8,1.7,'Figure2_C__SingleR_vs_'+other)
  significance(d,i,3,5.4-i*.6,.11,'Figure2_D__SingleR_vs_'+other)
 key(c,method_handles(),locs=('center left',));key(d,method_handles(),locs=('center left',))
 source(donor,'Figure2_CD','Equal-participant averages across repeats; 39 positive and 34 usable negative-reference participants.')
 save(fig,'Figure_2_Identity_and_depth')

def fig3():
 fig,ax=plt.subplots(3,1,figsize=(180/25.4,232/25.4))
 fig.subplots_adjust(left=.14,right=.978,top=.957,bottom=.065,hspace=.58)
 flow=table('hatje_sample_errors.tsv')
 base=flow[(flow.denominator=='nonplatelet')&(flow.tissue=='RBCdepl')&flow.method.isin(M+['Author_annotation'])]
 tech=['10X3prime','10Xfixed','Parse','HIVE'];names=['10x 3′','Flex','Parse','HIVE'];methods=M+['Author_annotation']
 for axis,dom,letter,title in zip(ax[:2],['provided_cell_set','frozen_QC'],'AB',['Before additional RNA QC','After frozen RNA QC']):
  z=base[base.domain==dom]
  for j,m in enumerate(methods):
   for i,t in enumerate(tech):
    q=z[(z.method==m)&(z.technology==t)].sort_values('donor');xx=np.repeat(i+(j-2)*.14,len(q))
    axis.scatter(xx,q.absolute_error_pp,c=C[m],marker=MK[m],s=29,edgecolors='white' if m!='Author_annotation' else None,lw=.5)
    axis.plot([xx[0]-.055,xx[0]+.055],[q.absolute_error_pp.mean()]*2,c=C[m],lw=1.8)
  axis.set_xticks(range(4),names);axis.set_xlim(-.52,3.52);axis.set_ylim(-1,84);axis.set_yticks([0,20,40,60])
  axis.set_ylabel('Absolute flow error\n(percentage points)');style(axis,letter,title);key(axis,method_handles(methods),ncol=3,locs=('upper left','upper right'))
 source(base[base.domain.isin(['provided_cell_set','frozen_QC'])],'Figure3_AB','All matched-flow donor errors in RBC-depleted preparations; HIVE A/B/C are separate donors.')
 retain=table('hatje_source_label_QC_decomposition.tsv')
 retain=retain[(retain.tissue=='RBCdepl')&(retain.domain=='frozen_QC')]
 for j,(field,col,mark) in enumerate([('source_neutrophil_retention','#008A6C','o'),('source_other_retention','#2271B2','s')]):
  for i,t in enumerate(tech):
   q=retain[retain.technology==t].sort_values('donor');xx=i+(j-.5)*.2+np.linspace(-.05,.05,len(q));yy=100*q[field]
   ax[2].scatter(xx,yy,c=col,marker=mark,s=30,edgecolors='white',lw=.5)
   ax[2].plot([i+(j-.5)*.2-.07,i+(j-.5)*.2+.07],[yy.mean()]*2,c=col,lw=1.9)
 ax[2].set_xticks(range(4),names);ax[2].set_xlim(-.45,3.45);ax[2].set_ylim(-4,130);ax[2].set_yticks([0,25,50,75,100])
 ax[2].set_ylabel('Source-labeled cells retained (%)');style(ax[2],'C','Selective retention under frozen QC')
 key(ax[2],[Line2D([],[],ls='',marker=m,c=c,label=l,ms=5) for m,c,l in [('o','#008A6C','Source neutrophil label'),('s','#2271B2','Other source labels')]],ncol=2,locs=('upper left','upper right'))
 source(retain,'Figure3_C','Source annotation provides a descriptive QC diagnostic only, not independent identity truth.')
 save(fig,'Figure_3_Flow_and_filtering')

def fig4():
 fig,axes=plt.subplots(2,2,figsize=(180/25.4,199/25.4))
 fig.subplots_adjust(left=.13,right=.978,top=.939,bottom=.106,wspace=.48,hspace=.55)
 a,b,c,d=axes.ravel();pairs=table('kwok_all_patient_pairs.tsv')
 pa=pairs[(pairs.domain=='frozen_QC')&pairs.method.isin(M)];ids=sorted(pa.patient.unique())
 for j,m in enumerate(M):
  z=pa[pa.method==m].set_index('patient').reindex(ids)
  a.scatter(np.arange(9)+(j-1.5)*.18,z.method_change_pp,c=C[m],marker=MK[m],s=20,edgecolors='white',lw=.25)
 a.axhline(0,c='#7C848B',lw=.9,ls='--');a.set_xticks(range(9),[p.removeprefix('S')+('†' if p in ['S066','S099','S104'] else '') for p in ids],rotation=50,ha='right')
 a.set_xlim(-.55,8.55);a.set_ylim(-43,5);a.set_yticks([-40,-30,-20,-10,0]);a.set_xlabel('Patient ID (S prefix omitted)')
 a.set_ylabel('Recovery − acute\n(percentage points)');style(a,'A','Nine patient pairs');key(a,method_handles(),locs=('lower left','lower right'),ncol=2,fontsize=8.1)
 source(pa,'Figure4_A','All nine patients, all four primary methods; dagger denotes a same-batch pair.')
 met=table('protein_method_metrics_by_sample.tsv')
 z=met[(met.dataset=='kwok')&(met.method=='SingleR_pruned')&met.domain.isin(['frozen_QC','P12_relaxed_QC'])]
 dp=z.groupby(['domain','donor'],as_index=False)[['positive_QC_retention','negative_QC_retention']].mean()
 for i,dom in enumerate(['frozen_QC','P12_relaxed_QC']):
  for j,(field,col,mark) in enumerate([('positive_QC_retention','#008A6C','o'),('negative_QC_retention','#2271B2','s')]):
   yy=100*dp.loc[dp.domain==dom,field].dropna();xx=i+(j-.5)*.22+RNG.uniform(-.04,.04,len(yy))
   b.scatter(xx,yy,c=col,marker=mark,s=18,alpha=.75,edgecolors='white',lw=.3)
   b.plot([i+(j-.5)*.22-.075,i+(j-.5)*.22+.075],[yy.mean()]*2,c='black',lw=1.9)
 b.set_xticks([0,1],['Frozen\nQC','Alternative\nQC']);b.set_xlim(-.42,1.42);b.set_ylim(-4,134);b.set_yticks([0,25,50,75,100])
 b.set_ylabel('Reference cells retained (%)');style(b,'B','Denominator retention')
 key(b,[Line2D([],[],ls='',marker=mark,c=col,label=lab,ms=5) for mark,col,lab in [('o','#008A6C','Protein positive'),('s','#2271B2','Protein negative')]],locs=('upper left','upper right'))
 source(dp,'Figure4_B','Participant means of positive/negative QC retention. Pooled-cell retention is in Table 2 source data.')
 ps=pairs[(pairs.method=='SingleR_pruned')&pairs.domain.isin(['provided_cell_set','frozen_QC','P12_relaxed_QC'])]
 for patient,g in ps.groupby('patient'):
  r=g.set_index('domain').reindex(['provided_cell_set','frozen_QC','P12_relaxed_QC']);same=bool(g.same_batch.iloc[0])
  c.plot(range(3),r.method_change_pp,c=BC['same' if same else 'cross'],ls='-' if same else '--',
       marker='o' if same else 's',lw=1.6 if same else 1.1,alpha=.95 if same else .65,ms=3.6)
 c.axhline(0,c='#7C848B',lw=.9,ls='--');c.set_xticks(range(3),['Source\ncells','Frozen\nQC','Alternative\nQC'])
 c.set_xlim(-.12,2.12);c.set_ylim(-33,16);c.set_yticks([-30,-20,-10,0,10]);c.set_ylabel('Recovery − acute\n(percentage points)');style(c,'C','Same method, fixed QC choices')
 significance(c,1,2,3.6,.8,'Figure4_C__alternative_vs_frozen')
 batch_handles=[Line2D([],[],c=BC['same'],marker='o',ms=4,label='Same batch (3)'),Line2D([],[],c=BC['cross'],marker='s',ls='--',ms=4,label='Batch changed (6)')]
 key(c,batch_handles,locs=('upper left','upper right'),fontsize=8.2)
 source(ps,'Figure4_C','Within-patient computational sensitivity; lines across domains are not additional biological time points.')
 dec=table('Kwok_paired_filter_pruning_decomposition.tsv');dec=dec[dec.domain=='P12_relaxed_QC'].copy()
 dec['same_batch']=dec.patient.isin(['S066','S099','S104'])
 for i,field in enumerate(['selection_change_component_pp','pruning_change_component_pp']):
  for same in [False,True]:
   q=dec[dec.same_batch==same];xx=i+np.linspace(-.075,.075,len(q))
   d.scatter(xx,q[field],c=BC['same' if same else 'cross'],marker='o' if same else 's',s=28,edgecolors='white',lw=.4)
  mean=dec[field].mean();d.plot([i-.18,i+.18],[mean]*2,c='black',lw=2)
 d.set_xticks([0,1],['Cell\nselection','SingleR\nre-pruning']);d.set_xlim(-.45,1.6);d.set_ylim(-2,36);d.set_yticks([0,10,20,30])
 d.axhline(0,c='#7C848B',lw=.8,ls='--');d.set_ylabel('Shift in paired change\n(percentage points)');style(d,'D','Explaining the altered estimate')
 key(d,batch_handles,locs=('upper right','upper left'),fontsize=8.2)
 source(dec,'Figure4_D','Previously computed post-comparison algebraic decomposition; no new threshold fitting.')
 save(fig,'Figure_4_Patient_consequences')

def fig5():
 fig,axes=plt.subplots(2,2,figsize=(180/25.4,180/25.4))
 fig.subplots_adjust(left=.118,right=.976,top=.938,bottom=.105,wspace=.43,hspace=.57)
 a,b,c,d=axes.ravel()
 abc=table('abc_by_donor_subtype.tsv');abc=abc[(abc.domain=='frozen_QC')&abc.method.isin(M)]
 plaque=table('protein_method_metrics_by_sample.tsv');plaque=plaque[(plaque.dataset=='plaque')&(plaque.domain=='frozen_QC')&plaque.method.isin(M)]
 neg=abc[abc.physical_truth=='negative'].groupby(['method','donor'],as_index=False).agg(called=('called','sum'),provided=('provided','sum'),rejected=('rejected','sum'))
 neg['FPR_percent']=100*neg.called/neg.provided
 for i,m in enumerate(M):
  z=abc[(abc.physical_truth=='positive')&(abc.method==m)]
  a.scatter(i+np.linspace(-.08,.08,len(z)),100*z.detection_all,c=C[m],marker=MK[m],s=32,edgecolors='white',lw=.4)
  z=neg[neg.method==m];b.scatter(i+RNG.uniform(-.09,.09,len(z)),z.FPR_percent,c=C[m],marker=MK[m],s=23,edgecolors='white',lw=.4)
  z=plaque[plaque.method==m]
  c.scatter(i+RNG.uniform(-.1,.1,len(z)),100*z.sensitivity_end_to_end,c=C[m],marker=MK[m],s=29,edgecolors='white',lw=.4)
  d.scatter(i+RNG.uniform(-.1,.1,len(z)),100*z.FPR_conditional_QC,c=C[m],marker=MK[m],s=29,edgecolors='white',lw=.4)
 for ax,letter,title in zip([a,b,c,d],'ABCD',['ABC: mature positives','ABC: sorted negative controls','Plaque: protein positives','Plaque: protein negatives']):
  ax.set_xticks(range(4),[LABEL[m] for m in M],rotation=30,ha='right');ax.set_xlim(-.45,3.45);style(ax,letter,title)
 a.set_ylim(-4,105);a.set_ylabel('Positive recovery (%)');b.set_ylim(-3,103);b.set_ylabel('Negative-control FPR (%)')
 c.set_ylim(-4,105);c.set_ylabel('Positive recovery (%)');d.set_ylim(-.025,.22);d.set_ylabel('Negative-control FPR (%)')
 for ax in [a,b,c,d]:key(ax,method_handles())
 source(abc[abc.physical_truth=='positive'],'Figure5_A','Mature physical positive controls, two donor aliases.')
 source(neg,'Figure5_B','All mature other-lineage physical negatives by donor alias, including NK errors.')
 source(plaque,'Figure5_CD','All six measured RNA/protein tissue samples and all independent-control counts.')
 save(fig,'Figure_5_Physical_and_tissue_controls')

def graphical_abstract():
 # Native paths, editable labels and observed patient data; no raster illustration.
 fig=plt.figure(figsize=(210/25.4,126/25.4))
 ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,210);ax.set_ylim(0,126);ax.axis('off')
 ink='#182D3B';muted='#526675';teal='#008A6C';blue='#2271B2';purple='#7854A8';orange='#D55E00'
 ax.text(10,117,'Reliable neutrophil measurements need independent references',fontsize=13.2,color=ink,ha='left',va='center')
 ax.plot([10,200],[110,110],color='#CAD5DA',lw=1)
 for x,num,title in [(10,'01','Measure independently'),(79,'02','Audit annotation and QC'),(147,'03','Check patient changes')]:
  ax.text(x,102,num,fontsize=9.5,color=teal,va='center');ax.text(x+7,102,title,fontsize=10.2,color=ink,va='center')
 # A biological cell illustration with a connected multilobed nucleus.
 theta=np.linspace(0,2*np.pi,100);rad=15*(1+.025*np.cos(7*theta)+.018*np.sin(11*theta))
 verts=np.c_[37+rad*np.cos(theta),76+rad*np.sin(theta)]
 ax.add_patch(PathPatch(MPath(verts,closed=True),facecolor='#F7ECF0',edgecolor='#9D7A91',lw=1.2))
 for xy,w,h,ang in [((30.5,78),8,10,25),((38,83),10,8,-10),((44,75),8,10,30)]:
  ax.add_patch(Ellipse(xy,w,h,angle=ang,facecolor=purple,edgecolor='#59417D',lw=.8))
 ax.plot([33,36,40,43],[80,82,80,77],color=purple,lw=3.2,solid_capstyle='round')
 crng=np.random.default_rng(41)
 for x,y in crng.uniform([24,64],[49,88],(95,2)):
  if (x-37)**2+(y-76)**2<13**2 and min((x-30.5)**2+(y-78)**2,(x-38)**2+(y-83)**2,(x-44)**2+(y-75)**2)>25:
   ax.add_patch(Circle((x,y),.5,facecolor='#BA7D9B',edgecolor='none',alpha=.7))
 # Surface antibody schematics: branch positions intentionally illustrative.
 for ang in [-.3,.55,1.15,2.25,3.1,4.2,5.15]:
  v=np.array([np.cos(ang),np.sin(ang)]);base=np.array([37,76])+v*15
  end=base+v*3.5;normal=np.array([-v[1],v[0]])
  ax.plot([base[0],end[0]],[base[1],end[1]],color=teal,lw=1.1)
  for sign in [-1,1]:
   tip=end+v*1.8+normal*1.5*sign;ax.plot([end[0],tip[0]],[end[1],tip[1]],color=teal,lw=1.1)
 ax.text(37,52,'RNA + measured protein',ha='center',fontsize=9.3,color=ink)
 # Small flow-density reference, explicitly an icon, not a dataset.
 xx=np.linspace(0,1,70);yy=np.exp(-((xx-.34)/.16)**2)+.65*np.exp(-((xx-.76)/.1)**2)
 ax.plot(15+xx*19,34+yy*7,color=blue,lw=1.4);ax.plot([15,34],[34,34],color=ink,lw=.8)
 ax.text(25,28,'Matched flow',ha='center',fontsize=8.6,color=ink)
 # Physical separation icon with separately labeled cell populations.
 for j in range(3):
  ax.add_patch(Circle((49+j*3,38),.85,facecolor=teal,edgecolor='none'))
  ax.add_patch(Circle((49+j*3,34),.85,facecolor=blue,edgecolor='none'))
 ax.text(52,28,'Physical sorting',ha='center',fontsize=8.6,color=ink)
 ax.add_patch(FancyArrowPatch((65,73),(75,73),arrowstyle='-|>',mutation_scale=13,lw=1.4,color=muted))
 # Three explicit checks and selective retention shown with measured percentages.
 for y,title,subtitle,col in [(87,'Positive recovery','Are expected cells recovered?',teal),(72,'Negative-control errors','Are other lineages miscalled?',blue),(57,'Denominator retention','Which cells survive filtering?',orange)]:
  ax.add_patch(Circle((82,y),2.6,facecolor=col,edgecolor='none'))
  ax.plot([80.6,81.8,83.6],[y,y-1,y+1.3],color='white',lw=1.3)
  ax.text(87,y+1.5,title,fontsize=10,color=ink,va='center')
  ax.text(87,y-3,subtitle,fontsize=8.3,color=muted,va='center')
 ax.text(81,41,'Under the tested alternative QC',fontsize=8.4,color=muted)
 ax.text(81,33,'78.5%',fontsize=17,color=teal);ax.text(106,33,'3.4%',fontsize=17,color=blue)
 ax.text(81,27,'protein positive',fontsize=8,color=ink);ax.text(108,27,'protein negative',fontsize=8,color=ink)
 ax.add_patch(FancyArrowPatch((136,73),(144,73),arrowstyle='-|>',mutation_scale=13,lw=1.4,color=muted))
 # Actual, source-linked patient changes, rather than an invented conceptual trend.
 plot=fig.add_axes([.739,.365,.217,.36])
 pairs=table('kwok_all_patient_pairs.tsv')
 z=pairs[(pairs.method=='SingleR_pruned')&pairs.domain.isin(['frozen_QC','P12_relaxed_QC'])]
 for patient,g in z.groupby('patient'):
  yy=g.set_index('domain').reindex(['frozen_QC','P12_relaxed_QC']).method_change_pp
  plot.plot([0,1],yy,'o-',c=teal,lw=1,ms=2.7,alpha=.72)
 plot.axhline(0,c='#89979F',lw=.8,ls='--');plot.set_xlim(-.12,1.12);plot.set_ylim(-31,4)
 plot.set_xticks([0,1],['Frozen\nQC','Alternative\nQC']);plot.set_yticks([-30,-20,-10,0]);plot.tick_params(labelsize=8)
 plot.set_ylabel('Recovery − acute (pp)',fontsize=8.3,labelpad=2)
 for sp in plot.spines.values():sp.set_visible(True);sp.set_linewidth(1)
 plot.grid(False)
 key(plot,[Line2D([],[],c=teal,marker='o',ms=3,label='SingleR; 9 pairs')],locs=('lower right','lower left'),fontsize=7.3)
 ax.text(178,30,'9/9  →  3/9',ha='center',fontsize=15,color=ink)
 ax.text(178,24,'pairs with estimated decreases',ha='center',fontsize=8.1,color=ink)
 ax.add_patch(Rectangle((10,8),190,11,facecolor='#EDF5F3',edgecolor='none'))
 ax.text(105,13.6,'Validate cell recovery and the denominator before interpreting patient change',ha='center',va='center',fontsize=10,color='#185C4D')
 source(z,'Graphical_Abstract_patient_data','Actual patient changes in the schematic. Cell and flow icons are conceptual, not measured micrographs or curves.')
 # Diagram axes intentionally have no Cartesian frame; its numerical inset does.
 for ext in ['svg','pdf','png']:fig.savefig(F/('Graphical_Abstract.'+ext),dpi=300,facecolor='white')
 AUDIT.append({'figure':'Graphical_Abstract','width_mm':210,'height_mm':126,'Arial':ARIAL,'native_vector':True,'schematic_and_measured_elements_explicitly_separated':True})
 plt.close(fig)

if __name__=='__main__':
 fig1();fig2();fig3();fig4();fig5();graphical_abstract()
 (P/'audit/figure_geometry_and_legends.json').write_text(json.dumps(AUDIT,indent=2)+'\n')
 (O/'PANEL_DATA_INDEX.json').write_text(json.dumps(PANELS,indent=2)+'\n')
 print('FIGURES_CREATED',len(AUDIT),'PANEL_TABLES',len(PANELS))
