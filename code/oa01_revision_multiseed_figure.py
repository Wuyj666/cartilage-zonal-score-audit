from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R=Path.cwd();O=R/'outputs/OA01_论文修订_2026-11-20';A=O/'analysis';F=O/'figures'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
c=pd.read_csv(A/'paired_condition_differences.csv').query('module=="MZ"');w=pd.read_csv(A/'within_condition_seed_pairs.csv').query('module=="MZ"');d=pd.read_csv(A/'primary_MZ_attribution.csv');seeds=[0,1,2,7,42,100,20261118];sl=['0','1','2','7','42','100','20261118']
fig=plt.figure(figsize=(11.6,7.5),layout='constrained');gs=fig.add_gridspec(2,3,height_ratios=[1,1.04])
units=[('single_cell','normal','Normal library'),('single_cell','OA','OA library'),('GeoSeq','OA_donor_weighted','OA tissue: donor-weighted')]
for i,(p,u,label)in enumerate(units):
 ax=fig.add_subplot(gs[0,i]);s=c[(c.platform==p)&(c.unit==u)].set_index('seed').loc[seeds];r=d[(d.platform==p)&(d.unit==u)].iloc[0];ax.axhspan(-r.within_condition_RMS,r.within_condition_RMS,color='#E6EDF2',label='Within-condition ±RMS');ax.axhline(0,color='#727C83',lw=.8);ax.scatter(range(7),s.signed_difference,color='#53728B',s=25,zorder=3);ax.scatter(4,s.loc[42,'signed_difference'],color='#C27A24',s=45,zorder=4);ax.axhline(r.mean_paired_shift,color='#15827D',ls='--',lw=1.2)
 ax.set_xticks(range(7),sl,rotation=45,ha='right',fontsize=7);ax.set_xlabel('Fixed control-draw seed');ax.set_ylabel('Paired MZ mean-score difference');ax.set_title(chr(65+i)+'  '+label,loc='left',fontsize=10,fontweight='bold');ax.text(.02,.03,f'Mean {r.mean_paired_shift:+.4f}\nWithin-condition RMS {r.within_condition_RMS:.4f}\n|Mean| / RMS {r.absolute_mean_to_RMS:.2f}',transform=ax.transAxes,fontsize=8,va='bottom',bbox={'facecolor':'white','alpha':.85,'edgecolor':'none'});ax.margins(y=.24)
 lo=min(s.signed_difference.min(),-r.within_condition_RMS);hi=max(s.signed_difference.max(),r.within_condition_RMS);span=hi-lo;ax.set_ylim(lo-.55*span,hi+.3*span)
 if i==0:ax.legend(handles=[Line2D([0],[0],color='#15827D',ls='--',label='Across-seed paired mean'),Line2D([0],[0],color='#E6EDF2',lw=7,label='Within-condition ±RMS')],fontsize=7,loc='upper left',frameon=False)
ax=fig.add_subplot(gs[1,:2]);ax.set_title('D  Label disagreement: changing seeds versus changing conditions',loc='left',fontsize=10,fontweight='bold')
for i,(p,u,label)in enumerate(units):
 for j,(src,col)in enumerate([(w,'#839BAD'),(c,'#C27A24')]):
  vals=src[(src.platform==p)&(src.unit==u)].label_disagreement.to_numpy()*100;x=i+(j-.5)*.28;ax.scatter(x+np.linspace(-.065,.065,len(vals)),vals,s=15 if j==0 else 26,color=col,alpha=.75);ax.plot([x-.08,x+.08],[vals.mean()]*2,color='#233442',lw=2)
ax.set_xticks(range(3),['Normal library\n3,929 cells','OA library\n6,480 cells','OA tissue\n4 donors / 6 regions']);ax.set_ylabel('Label disagreement (%)');ax.set_ylim(-.6,27);ax.grid(axis='y',alpha=.15);ax.legend(handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor='#839BAD',label='Within condition: 21 seed pairs × 2'),Line2D([0],[0],marker='o',color='none',markerfacecolor='#C27A24',label='Between conditions: 7 matched seeds')],fontsize=7,loc='upper left',frameon=False)
ax=fig.add_subplot(gs[1,2]);ax.set_title('E  OA matching across seven draws',loc='left',fontsize=10,fontweight='bold');ss=pd.read_csv(A/'tissue_seed_summary.csv').query('platform=="GeoSeq"')
paired=ss.pivot(index='seed',columns='condition',values='matching').loc[seeds]*100
ax.vlines(range(7),paired.min(axis=1),paired.max(axis=1),color='#AEBAC3',lw=1.4,zorder=1)
ax.scatter(range(7),paired['B'],facecolors='white',edgecolors='#53728B',s=58,linewidths=1.5,marker='o',label='B: original background',zorder=2)
ax.scatter(range(7),paired['D'],color='#C27A24',s=22,marker='s',label='D: QC background',zorder=3)
ax.set_xticks(range(7),sl,rotation=45,ha='right',fontsize=7);ax.set_ylim(12,30);ax.set_yticks([16.666667,20.833333,25],['16.7','20.8','25.0']);ax.set_ylabel('Donor-mean anatomical matching (%)');ax.set_xlabel('Fixed control-draw seed');ax.grid(axis='y',alpha=.15);ax.legend(fontsize=7,loc='upper right',frameon=False)
for ext in ['svg','pdf','png']:fig.savefig(F/f'Figure_3.{ext}',dpi=300,bbox_inches='tight')
plt.close(fig)
print('Updated Figure 3: signed score shifts, within-condition variation, label changes and donor matching.')
