import sys,json,gzip,re,time
import numpy as np,pandas as pd
from oa01_v2_common import *
sys.stdout.reconfigure(encoding='utf-8');T=time.perf_counter();old=ROOT/'outputs/OA01_定题预研究_2026-11-18'
a=pd.read_csv(old/'样本使用表_124行.csv').sort_values('matrix_column').reset_index(drop=True)
c=pd.read_csv(ROOT/'work/GSE254844_processed_counts.txt.gz',sep=r'\s+',index_col=0);assert list(c.columns)==list(a.original_matrix_column)
genes=pd.Index(c.index,dtype='string');counts=c.T.to_numpy(dtype=float);tot=counts.sum(axis=1);ng=(counts>0).sum(axis=1)
X=np.log1p(counts/tot[:,None]*10000);keep=(tot>=1000)&(ng>=200);stress=(tot>=10000)&(ng>=1000)
a['v2_QC_keep']=keep;a['v2_stress_keep']=stress;a['detected_genes']=ng
write(a,'组织块v2样本使用表.csv')
missing=[]
for gene in ['DKK1','BGLAP']:
    h=json.loads((WORK/(gene+'_hgnc.json')).read_text())['response']['docs'][0]
    names=[gene]+h.get('alias_symbol',[])+h.get('prev_symbol',[])+[h['ensembl_gene_id']]
    found=[g for g in genes if g in names or any(g.startswith(name+'.')for name in [h['ensembl_gene_id']])]
    source=(WORK/'gencode_target_gene_records.txt').read_text(encoding='utf-8')
    missing.append({'gene':gene,'official_names_and_id':';'.join(names),'matching_matrix_rows':';'.join(found),'present_in_declared_GENCODE':'gene_name "'+gene+'"'in source,'action':'No identifier repair possible; do not substitute readthrough or impute zero'if not found else 'source-supported mapping available'})
write(pd.DataFrame(missing),'缺失基因来源核查.csv');assert not any(x['matching_matrix_rows']for x in missing),'Review sourced correction before continuing'
tar,co=get_controls(X,genes,CFG['endpoints']);_,cq=get_controls(X[keep],genes,CFG['endpoints'])
prev=pd.read_csv(old/'实际控制基因_全部固定种子.csv');prev=prev[prev.seed==42]
assert all(set(co[z])==set(prev[prev.score==z].control_gene)for z in ZONES)
write(pd.concat([ctrl_table(co,{'background':'v1_all'}),ctrl_table(cq,{'background':'recomputed_QC'})]),'组织块两种背景控制基因.csv')
ctrlcmp=[]
for z in ZONES:
    x=set(co[z]);y=set(cq[z]);ctrlcmp.append({'module':z,'old_n':len(x),'new_n':len(y),'jaccard':len(x&y)/len(x|y)})
write(pd.DataFrame(ctrlcmp),'组织块背景控制集变化.csv')
# Exact correction of the original erroneous prose, without altering frozen v1 results.
ix=a.index[a.GSM=='GSM8058839'][0];corr=[]
for z in ZONES:
    tv=X[ix,genes.get_indexer(tar[z])];cv=X[ix,genes.get_indexer(co[z])]
    corr.append({'GSM':'GSM8058839','module':z,'target_nonzero_genes':int(sum(tv>0)),'control_nonzero_genes':int(sum(cv>0)),'target_mean_logCP10k':tv.mean(),'control_mean_logCP10k':cv.mean(),'module_score':tv.mean()-cv.mean(),'nonzero_controls':';'.join(co[z][cv>0])})
write(pd.DataFrame(corr),'GSM8058839目标与控制背景更正.csv')
branches={'A_baseline':(np.ones(len(a),dtype=bool),co),'B_QC_only':(keep,co),'C_background_only':(np.ones(len(a),dtype=bool),cq),'D_QC_and_background':(keep,cq)}
allblocks=[];regions=[];diagn=[];eps=[]
for branch,(mask,ctrl)in branches.items():
    groups=list(a[mask].groupby(['analysis_donor','region_id','zone']).groups.items())
    for scheme in ['mean_log','median_log','pooled_counts']:
        arr=[];meta=[]
        for (donor,region,layer),idx in groups:
            if scheme=='mean_log':v=X[idx].mean(axis=0)
            elif scheme=='median_log':v=np.median(X[idx],axis=0)
            else:
                v=counts[idx].sum(axis=0);v=np.log1p(v/v.sum()*10000)
            arr.append(v);meta.append({'donor':donor,'region':region,'layer':layer,'n_libraries':len(idx)})
        arr=np.vstack(arr);s=score(arr,genes,tar,ctrl);b=pd.DataFrame(meta);b['branch']=branch;b['scheme']=scheme;b['predicted']=predict(s);b['correct']=b.layer==b.predicted
        for j,z in enumerate(ZONES):b['score_'+z]=s[:,j]
        for gene in CFG['endpoints']:b[gene]=arr[:,genes.get_loc(gene)]
        complete=set(b.groupby('region').layer.agg(set).loc[lambda v:v.apply(lambda x:set(LAYERS).issubset(x))].index)
        b['complete_region']=b.region.isin(complete);allblocks.append(b)
        for region,sub in b[b.complete_region&b.layer.isin(LAYERS)].groupby('region'):
            regions.append({'branch':branch,'scheme':scheme,'region':region,'donor':sub.donor.iloc[0],'balanced_accuracy':sub.correct.mean(),'CZ_rate':(sub.predicted=='CZ').mean()})
        diagn+=diagnostics(b,{'platform':'GeoSeq','branch':branch,'scheme':scheme});eps+=endpoint_rows(b,{'branch':branch,'scheme':scheme})
blocks=pd.concat(allblocks);reg=pd.DataFrame(regions);ep=pd.DataFrame(eps)
write(blocks,'组织块v2全部区域层次评分.csv');write(reg,'组织块v2区域定位结果.csv');write(pd.DataFrame(diagn),'组织块v2探索性诊断.csv');write(ep,'组织块v2终点区域结果.csv')
don=reg.groupby(['branch','scheme','donor']).agg(balanced_accuracy=('balanced_accuracy','mean'),complete_regions=('region','size'),CZ_rate=('CZ_rate','mean')).reset_index();write(don,'组织块v2逐供者定位.csv')
ed=ep.groupby(['branch','scheme','donor','gene']).agg(D_anat=('D_anat','mean'),D_score=('D_score','mean'),defined_regions=('D_score','count'),complete_regions=('region','size'),F_anat=('F_anat','mean'),F_score=('F_score','mean')).reset_index();ed.loc[ed.defined_regions<ed.complete_regions,'D_score']=np.nan;ed['delta_F']=ed.F_score-ed.F_anat;write(ed,'组织块v2终点逐供者结果.csv')
prior=pd.read_csv(old/'逐供者定位结果.csv');prior=prior[prior.seed==42].sort_values(['scheme','donor'])
new=don[don.branch=='A_baseline'].sort_values(['scheme','donor']);assert np.allclose(prior.balanced_accuracy,new.balanced_accuracy)
common=set(reg[reg.branch=='D_QC_and_background'].region)
commonreg=reg[reg.region.isin(common)];cd=commonreg.groupby(['branch','scheme','donor']).balanced_accuracy.mean().reset_index();write(cd,'组织块共同区域集合对照.csv')
summary=don[don.donor!='SC1'].groupby(['branch','scheme']).agg(mean_accuracy=('balanced_accuracy','mean'),donors=('donor','nunique'),regions=('complete_regions','sum')).reset_index()
same=cd[cd.donor!='SC1'].groupby(['branch','scheme']).balanced_accuracy.mean().reset_index(name='common_region_accuracy');summary=summary.merge(same,on=['branch','scheme']);write(summary,'组织块四分支基准对照.csv')
run={'elapsed_seconds':time.perf_counter()-T,'QC_removed':a.loc[~keep,'GSM'].tolist(),'QC_stress_same_retention':bool(np.array_equal(keep,stress)),'v1_control_sets_exact_match':True,'v1_donor_accuracy_exact_match':True,'remaining_libraries':int(keep.sum())}
(OUT/'组织块v2运行记录.json').write_text(json.dumps(run,indent=2),encoding='utf-8')
print(pd.DataFrame(corr).to_string(index=False));print(pd.DataFrame(missing).to_string(index=False));print(summary.to_string(index=False));print(don[don.scheme=='mean_log'].to_string(index=False));print(run)
