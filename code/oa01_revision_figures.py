from pathlib import Path
import json,hashlib,shutil
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import FancyBboxPatch
ROOT=Path.cwd();SRC=ROOT/'outputs/OA01_正式验证_v2_2026-11-18';OUT=ROOT/'outputs/OA01_论文修订_2026-11-20'
FIG=OUT/'figures';TAB=OUT/'source_tables'
for p in [FIG,TAB,OUT/'reproduction']:p.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':11,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
COL={'SZ':'#15827D','MZ':'#C27A24','DZ':'#4A68A5','CZ':'#9C6097'};DONS=['SOA1','SOA2','SOA3','SOA4'];LAY=['SZ','MZ','DZ'];Z=list(COL)
reads=[]
def rd(name):
 p=SRC/name;reads.append({'file':name,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()});return pd.read_csv(p)
def csv(d,name):d.to_csv(TAB/name,index=False,encoding='utf-8-sig')
def save(fig,n):
 for ext in ['svg','pdf','png']:fig.savefig(FIG/f'Figure_{n}.{ext}',dpi=300,bbox_inches='tight')
 plt.close(fig)
def title(ax,letter,text):ax.set_title(text,loc='left',pad=12);ax.text(-.10,1.06,letter,transform=ax.transAxes,fontweight='bold',fontsize=14,va='bottom')
n=rd('正常分层连续评分与标签.csv').query('mode=="audit"').copy();nd=rd('正常分层逐供者表现.csv').query('mode=="audit"')
b_all=rd('组织块v2全部区域层次评分.csv');b=b_all.query('branch=="D_QC_and_background" and scheme=="mean_log" and donor!="SC1" and complete_region').loc[lambda d:d.layer.isin(LAY)].copy()
bd_all=rd('组织块v2逐供者定位.csv');bd=bd_all.query('branch=="D_QC_and_background" and scheme=="mean_log" and donor!="SC1"')
def conf(d,kind):
 d=d.copy();d['weight']=d.groupby('donor').region.transform('nunique').rdiv(1/4)
 c=d.groupby(['layer','predicted']).weight.sum().unstack(fill_value=0).reindex(index=LAY,columns=Z,fill_value=0)*100
 for layer in LAY:assert abs(c.loc[layer].sum()-100)<1e-8
 cc=c.rename_axis('anatomical_layer').reset_index();cc.insert(0,'dataset',kind);return c,cc
nc,nct=conf(n,'GSE39795');bc,bct=conf(b,'GSE254844')
csv(pd.concat([nct,bct]),'F1_confusion_donor_weighted_percent.csv');csv(n,'F1_normal_blocks.csv');csv(b,'F1_OA_blocks.csv');csv(nd,'F1_normal_donors.csv');csv(bd,'F1_OA_donors.csv')
fig=plt.figure(figsize=(10.6,9.5),layout='constrained');gs=fig.add_gridspec(3,2,height_ratios=[1.1,1.4,1.5]);ax=fig.add_subplot(gs[0,:]);ax.axis('off');title(ax,'A','Data roles and independent units')
cards=[('GSE39795 | normal anatomy','4 donors × SZ / MZ / DZ\n12 microarrays; corrected symbols\nOne complete triplet per donor','#EAF4F3'),('GSE254844 | OA anatomy','4 OA donors → 8 original regions\n7 complete triplets → 6 after QC\nRep libraries aggregated within layers','#F5F0E8'),('GSE220243 | implementation','2 selected cartilage libraries\n3,929 normal + 6,480 OA cells\nPaired implementations; no anatomy truth','#EDF0F7')]
for j,(h,t,c)in enumerate(cards):
 x=.005+j*.335;ax.add_patch(FancyBboxPatch((x,.12),.32,.72,boxstyle='round,pad=.008',facecolor=c,edgecolor='#CAD0D6',transform=ax.transAxes));ax.text(x+.015,.72,h,transform=ax.transAxes,fontweight='bold',fontsize=9.3);ax.text(x+.015,.57,t,transform=ax.transAxes,va='top',linespacing=1.6,fontsize=9)
ax.text(.01,.015,'Geo-seq SC1: one non-OA donor retained separately in source tables; AS is not merged with SZ.',transform=ax.transAxes,fontsize=8,color='#555')
for j,(d,label)in enumerate([(nd,'Normal layers | corrected symbols'),(bd,'OA layers | QC + new controls')]):
 ax=fig.add_subplot(gs[1,j]);title(ax,chr(66+j),label);y=np.arange(len(d));v=d.balanced_accuracy.to_numpy()*100
 ax.hlines(y,0,v,color='#BAC2CA',lw=2);ax.scatter(v,y,c='#233F56',s=45,zorder=3)
 for x,yy in zip(v,y):ax.text(x+2,yy,f'{x:.1f}%',va='center',fontsize=8)
 labels=[str(r.donor)+(f" ({r.complete_regions} {'region' if r.complete_regions==1 else 'regions'})"if 'complete_regions'in d else '')for r in d.itertuples()]
 ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlim(-1,103);ax.set_xlabel('Anatomical-label matching (%)');ax.axvline(v.mean(),color='#9C6097',ls='--',lw=1);ax.text(.98,.95,f'Donor mean {v.mean():.1f}%',transform=ax.transAxes,ha='right',va='top',color='#7C4276');ax.grid(axis='x',alpha=.15)
for j,(c,label)in enumerate([(nc,'Normal | 4 donors, 12 layers'),(bc,'OA | 4 donors, 6 regions, 18 layers')]):
 ax=fig.add_subplot(gs[2,j]);title(ax,chr(68+j),label);ax.imshow(c.to_numpy(),vmin=0,vmax=100,cmap='Blues',aspect='auto')
 for i in range(3):
  for k in range(4):v=c.iloc[i,k];ax.text(k,i,f'{v:.1f}%',ha='center',va='center',color='white'if v>55 else '#18344A',fontsize=11)
 ax.set_xticks(range(4),Z);ax.set_yticks(range(3),LAY);ax.set_xlabel('Highest-score label');ax.set_ylabel('Recorded anatomical layer')
save(fig,1)

# Figure 2: all predefined SZ/DZ diagnostics, with full three-module tables retained.
dn=rd('正常分层探索性诊断.csv').query('mode=="audit"');db=rd('组织块v2探索性诊断.csv').query('branch=="D_QC_and_background" and scheme=="mean_log" and donor!="SC1"')
csv(dn,'F2_normal_all_modules.csv');csv(db,'F2_OA_all_modules.csv')
fig=plt.figure(figsize=(10.6,10.7),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1.5,1])
for j,(d,lab,unit)in enumerate([(dn,'Normal layers | 4 donors','ln-scaled RMA score'),(db,'OA layers | 6 regions in 4 donors','mean log1p(CP10k) score')]):
 ax=fig.add_subplot(gs[0,j]);title(ax,chr(65+j),lab);d=d[d.layer.isin(['SZ','DZ'])].copy();d['zorder']=d.layer.map({'SZ':0,'DZ':1});d=d.sort_values(['region','zorder']);y=np.arange(len(d));a=d.within_module_margin.to_numpy();c=d.cross_module_margin.to_numpy()
 ax.hlines(y,np.minimum(a,c),np.maximum(a,c),color='#C3C8CE',lw=1.4);ax.scatter(a,y,c='#15827D',s=35,label='Within-module peak margin',zorder=3);ax.scatter(c,y,c='#C27A24',s=32,marker='s',label='Cross-module winning margin',zorder=3)
 ax.axvline(0,color='#434B55',lw=.9);ax.set_yticks(y,[f'{r.region} · {r.layer} → {r.assigned}'for r in d.itertuples()]);ax.invert_yaxis();ax.set_xlabel(f'Margin ({unit}); >0 supports criterion');ax.grid(axis='x',alpha=.15)
 if j==0:ax.legend(loc='upper left',fontsize=7,frameon=True,facecolor='white',edgecolor='none')
for j,(d,lab)in enumerate([(n[n.donor==77],'Normal donor 77'),(b[b.region=='SOA1-2'],'OA region SOA1-2')]):
 ax=fig.add_subplot(gs[1,j]);title(ax,chr(67+j),lab+' | illustrative discordance');d=d.set_index('layer').loc[LAY]
 for z in Z:ax.plot(range(3),d['score_'+z],marker='o',color=COL[z],lw=1.6,label=z)
 ax.set_xticks(range(3),LAY);ax.set_xlabel('Recorded anatomical layer');ax.set_ylabel('Module score (ln-scaled RMA)' if j==0 else 'Module score (mean log1p(CP10k))');ax.grid(alpha=.15)
 for k,p in enumerate(d.predicted):ax.text(k+(.02 if k==0 else -.02 if k==2 else 0),.98,'label: '+p,ha=('left' if k==0 else 'right' if k==2 else 'center'),va='top',transform=ax.get_xaxis_transform(),fontsize=8)
 ax.margins(y=.22);ax.legend(ncol=4,fontsize=7,loc='lower left',frameon=False)
save(fig,2)

# Figure 3: paired per-cell outputs and donor-level technical branches.
sc=rd('单细胞逐细胞比较.csv.gz');scctrl=rd('单细胞控制集差异.csv');bulkctrl=rd('组织块背景控制集变化.csv');branches=['A_baseline','B_QC_only','C_background_only','D_QC_and_background']
fig=plt.figure(figsize=(10.6,8.5),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1]);trans=[]
for j,lib in enumerate(['normal','OA']):
 ax=fig.add_subplot(gs[0,j]);s=sc[sc.library==lib];c=pd.crosstab(s.faithful_label,s.audit_label).reindex(index=Z,columns=Z,fill_value=0);pct=c/len(s)*100;changed=int(s.label_changed.sum());title(ax,chr(65+j),f'{"Normal" if lib=="normal" else "OA"} library | {changed:,}/{len(s):,} changed ({changed/len(s)*100:.2f}%)')
 ax.imshow(pct,vmin=0,vmax=85,cmap='Blues',aspect='auto')
 for i,z1 in enumerate(Z):
  for k,z2 in enumerate(Z):
   val=int(c.iloc[i,k]);ax.text(k,i,f'{val:,}\n{pct.iloc[i,k]:.2f}%',ha='center',va='center',fontsize=8,color='white'if pct.iloc[i,k]>40 else '#17374B');trans.append({'library':lib,'faithful':z1,'audit':z2,'cells':val,'library_denominator':len(s),'percent':pct.iloc[i,k]})
 ax.set_yticks(range(4),Z);ax.set_xticks(range(4),Z);ax.set_ylabel('Text-reference implementation');ax.set_xlabel('Endpoint-excluded audit implementation')
csv(pd.DataFrame(trans),'F3_paired_cell_transitions.csv')
ax=fig.add_subplot(gs[1,0]);title(ax,'C','QC × background | 4 OA donors')
d=bd_all.query('scheme=="mean_log" and donor!="SC1"');csv(d,'F3_QC_background_donors.csv')
for i,don in enumerate(DONS):
 s=d[d.donor==don].set_index('branch').loc[branches];ax.plot(range(4),s.balanced_accuracy*100,marker=['o','s','^','v'][i],lw=1,color=['#97A3B2','#66798A','#A0ADB0','#BAC1C7'][i],label=don)
means=d.groupby('branch').balanced_accuracy.mean().reindex(branches)*100;ax.plot(range(4),means,color='#152F43',lw=2,marker='D',label='Donor mean')
for i,v in enumerate(means):ax.text(i,v+2,f'{v:.1f}%',ha='center',fontsize=8,color='#152F43')
ax.set_xticks(range(4),['A\nBaseline','B\nQC only','C\nBackground','D\nBoth']);ax.set_ylim(-3,62);ax.set_ylabel('Anatomical-label matching (%)');ax.grid(axis='y',alpha=.15);ax.legend(ncol=3,fontsize=7,frameon=False,loc='upper right')
ax=fig.add_subplot(gs[1,1]);title(ax,'D','Control-set overlap after background changes');x=np.arange(4)
ax.bar(x-.18,scctrl.jaccard,.34,color='#647E9B',label='Single-cell reference vs audit');ax.bar(x+.18,bulkctrl.jaccard,.34,color='#B99061',label='Geo-seq old vs QC background')
for shift,vals in [(-.18,scctrl.jaccard),(.18,bulkctrl.jaccard)]:
 for i,v in enumerate(vals):ax.text(i+shift,v+.015,f'{v:.2f}',ha='center',fontsize=8)
ax.set_xticks(x,Z);ax.set_ylim(0,1.14);ax.set_ylabel('Jaccard overlap');ax.legend(fontsize=7,frameon=False,loc='upper left');ax.grid(axis='y',alpha=.15);csv(scctrl,'F3_sc_control_overlap.csv');csv(bulkctrl,'F3_bulk_control_overlap.csv')
save(fig,'S1_seed42')

# Figure 4: estimability explicitly separated from a defined zero share.
ne=rd('正常分层终点对比_log2RMA.csv').query('mode=="audit"');be=rd('组织块v2终点逐供者结果.csv').query('branch=="D_QC_and_background" and scheme=="mean_log" and donor!="SC1"');csv(ne,'F4_normal_endpoint_contrasts.csv');csv(be,'F4_OA_endpoint_contrasts_and_shares.csv')
fig=plt.figure(figsize=(10.6,9.2),layout='constrained');gs=fig.add_gridspec(2,2);ax=fig.add_subplot(gs[0,0]);title(ax,'A','Is the surface contrast estimable?')
av=[];labels=[];ne_counts=[]
rob=pd.read_csv(OUT/'analysis/donor_robustness_summary.csv')
for cohort,ds,cols in [('Normal',ne,['D_anat_log2','D_score_log2']),('OA',be,['D_anat','D_score'])]:
 for don in ds.donor.unique():
  s=ds[ds.donor==don].set_index('gene');v=[pd.notna(s.loc[g,c])for g in ['MMP13','ADAMTS5']for c in cols];av.append(v);labels.append(str(don));
  plat='normal_array' if cohort=='Normal' else 'GeoSeq';cond='audit' if cohort=='Normal' else 'D';rr=rob[(rob.platform==plat)&(rob.condition==cond)&(rob.donor.astype(str)==str(don))];ne_counts.append(int(rr.seeds_donor_estimable.iloc[0]));
  for g in ['MMP13','ADAMTS5']:
   for c in cols:pass
display=np.column_stack([np.array(av,dtype=float),np.array(ne_counts)/7]);ax.imshow(display,cmap=ListedColormap(['#E5E8EB','#D0E7E5']),vmin=0,vmax=1,aspect='auto')
for i,value in enumerate(ne_counts):ax.text(4,i,f'{value}/7',ha='center',va='center',fontweight='bold',color='#185B58' if value else '#5F6367')
pd.DataFrame({'donor':labels,'label_estimable_seeds':ne_counts,'seeds':7}).to_csv(TAB/'F4_estimability_across_seeds.csv',index=False,encoding='utf-8-sig')
for i,row in enumerate(av):
 for k,val in enumerate(row):ax.text(k,i,'E'if val else 'NE',ha='center',va='center',fontweight='bold',color='#185B58'if val else '#5F6367')
ax.set_xticks(range(5),['MMP13\nanatomy','MMP13\nlabel','ADAMTS5\nanatomy','ADAMTS5\nlabel','Label E\nseeds / 7']);ax.set_yticks(range(8),labels);ax.axhline(3.5,color='white',lw=3);ax.set_ylabel('Normal donors (top); OA donors (bottom)');ax.text(.5,-.2,'E / NE: seed 42 status; final column: E frequency for both genes',transform=ax.transAxes,ha='center',fontsize=8)
csv(pd.DataFrame(av,index=labels,columns=['MMP13_anatomy','MMP13_label','ADAMTS5_anatomy','ADAMTS5_label']).rename_axis('donor').reset_index(),'F4_estimability.csv')
for idx,g in enumerate(['ADAMTS5','MMP13']):
 ax=fig.add_subplot(gs[0,1]if idx==0 else gs[1,0]);title(ax,'B'if idx==0 else 'C',f'Normal layers | {g} surface contrast');s=ne[ne.gene==g].sort_values('donor');y=np.arange(4);a=s.D_anat_log2.to_numpy();v=s.D_score_log2.to_numpy()
 for yy,aa,vv in zip(y,a,v):
  if np.isfinite(vv):ax.plot([aa,vv],[yy,yy],color='#BFC6CD',lw=2)
 ax.scatter(a,y,facecolors='white',edgecolors='#15827D',linewidths=1.5,s=65,label='Anatomical SZ');mask=np.isfinite(v);ax.scatter(v[mask],y[mask],c='#C27A24',marker='s',s=30,label='Score-assigned SZ',zorder=4)
 for yy in y[~mask]:ax.text(.98,yy,'NE',transform=ax.get_yaxis_transform(),ha='right',va='center',fontweight='bold',color='#666')
 ax.set_yticks(y,[str(x)for x in s.donor]);ax.invert_yaxis();ax.axvline(0,color='#BCC4CB',ls=':',zorder=0);ax.set_xlabel('SZ minus non-SZ mean (log2 RMA)');ax.grid(axis='x',alpha=.15);ax.margins(x=.18,y=.25);ax.legend(fontsize=7,frameon=False,loc='lower right')
ax=fig.add_subplot(gs[1,1]);title(ax,'D','OA equal-layer expression allocation');s=be.sort_values(['gene','donor']);y=np.arange(len(s));a=s.F_anat.to_numpy()*100;v=s.F_score.to_numpy()*100
ax.hlines(y,np.minimum(a,v),np.maximum(a,v),color='#BCC4CA',lw=1.8);ax.scatter(a,y,facecolors='white',edgecolors='#15827D',s=55,linewidths=1.4,label='Anatomical SZ');ax.scatter(v,y,c='#C27A24',s=24,marker='s',label='Score-assigned SZ',zorder=4)
ax.set_yticks(y,[f'{r.donor} · {r.gene}'for r in s.itertuples()]);ax.invert_yaxis();ax.set_xlim(-1.5,38);ax.set_ylim(8.2,-1.5);ax.legend(loc='upper right',fontsize=7,frameon=False)
for yy,rr in enumerate(s.itertuples()):
 if rr.gene=='MMP13' and rr.donor in ['SOA3','SOA4']:ax.text(1.6,yy,'anatomical share also 0',fontsize=7,va='center',color='#555')
ax.set_xlabel('Allocation share (%; back-transformed mean-log CP10k)');ax.grid(axis='x',alpha=.15);ax.text(.98,.01,'All label shares = 0; contrasts NE',transform=ax.transAxes,ha='right',va='bottom',fontsize=8,color='#555')
save(fig,4)

# Export every figure's underlying scientific inputs; no rescoring or statistical tests.
csv(bd_all,'S_all_branch_donor_matching.csv');csv(b_all,'S_all_branch_block_scores.csv')
csv(rd('组织块四分支基准对照.csv'),'S_branch_summary.csv');csv(rd('组织块共同区域集合对照.csv'),'S_common_region_donors.csv');csv(rd('组织块v2样本使用表.csv'),'S_GeoSeq_sample_use.csv');csv(rd('正常分层样本表.csv'),'S_normal_sample_use.csv');csv(rd('单细胞QC汇总.csv'),'S_sc_QC.csv')
csv(rd('正常分层评分基因覆盖.csv'),'S_normal_gene_coverage.csv');csv(rd('缺失基因来源核查.csv'),'S_missing_gene_audit.csv');csv(rd('单细胞基因覆盖.csv'),'S_sc_gene_coverage.csv');csv(rd('正常分层标识更正前后对照.csv'),'S_normal_identifier_correction.csv');csv(rd('GSM8058839目标与控制背景更正.csv'),'S_GSM8058839_erratum.csv')
csv(pd.DataFrame(reads).drop_duplicates(),'input_table_hashes.csv')
checks={'normal_mean':float(nd.balanced_accuracy.mean()),'OA_current_mean':float(bd.balanced_accuracy.mean()),'normal_confusion_rows_sum':nc.sum(axis=1).tolist(),'OA_confusion_rows_sum':bc.sum(axis=1).tolist(),'normal_donors':int(n.donor.nunique()),'OA_donors':int(b.donor.nunique()),'OA_regions':int(b.region.nunique()),'OA_layers':len(b),'normal_SZ_peaks':int(dn.query('layer=="SZ"').within_module_peak.sum()),'normal_DZ_peaks':int(dn.query('layer=="DZ"').within_module_peak.sum()),'normal_MZ_peaks':int(dn.query('layer=="MZ"').within_module_peak.sum()),'OA_SZ_peaks':int(db.query('layer=="SZ"').within_module_peak.sum()),'OA_DZ_peaks':int(db.query('layer=="DZ"').within_module_peak.sum())}
assert np.isclose(checks['normal_mean'],5/12) and np.isclose(checks['OA_current_mean'],5/24)
(OUT/'figure_checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8');shutil.copy2(__file__,OUT/'reproduction'/Path(__file__).name)
print(json.dumps(checks,indent=2))
