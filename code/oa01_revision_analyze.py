from pathlib import Path
import sys,json,gzip,hashlib,itertools,time
import pandas as pd,numpy as np,scipy.sparse as sp
from scipy.io import mmread
import oa01_v2_common as old
sys.stdout.reconfigure(encoding='utf-8');ROOT=Path.cwd();V=ROOT/'outputs/OA01_正式验证_v2_2026-11-18';OUT=ROOT/'outputs/OA01_论文修订_2026-11-20';A=OUT/'analysis';W=ROOT/'work/oa01_v2_20261118';T=time.perf_counter()
cfg=json.loads((OUT/'验证参数_v3.json').read_text(encoding='utf-8'));assert hashlib.sha256((OUT/'验证方案_v3_有限多种子.md').read_bytes()).hexdigest()==cfg['plan_sha256'];SEEDS=cfg['seeds'];Z=old.ZONES;LAY=old.LAYERS
def write(d,name):pd.DataFrame(d).to_csv(A/name,index=False,encoding='utf-8-sig')
ctrlrows=[];means=[];cross=[];within=[];donrows=[];ep=[];blocks=[];checks=[];decisions=[]
def controls(X,g,seed,exc,platform,condition):
 old.CFG['seed']=seed;tar,c=old.get_controls(X,g,exc)
 ctrlrows.extend({'platform':platform,'condition':condition,'seed':seed,'module':z,'gene':gene}for z in Z for gene in c[z]);return tar,c
def summarise(platform,units,weights,conditions,S,P):
 # units maps a reporting unit (library or donor-weighted cohort) to observation indices.
 for unit,idx in units.items():
  weights0=np.asarray(weights)[idx];weights0=weights0/weights0.sum();m={}
  for cond in conditions:
   m[cond]=np.array([np.average(S[(seed,cond)][idx],axis=0,weights=weights0)for seed in SEEDS])
   for i,seed in enumerate(SEEDS):
    for k,z in enumerate(Z):means.append(dict(platform=platform,unit=unit,condition=cond,seed=seed,module=z,mean_score=m[cond][i,k]))
   for i,j in itertools.combinations(range(len(SEEDS)),2):
    flip=np.average(P[(SEEDS[i],cond)][idx]!=P[(SEEDS[j],cond)][idx],weights=weights0)
    for k,z in enumerate(Z):within.append(dict(platform=platform,unit=unit,condition=cond,seed1=SEEDS[i],seed2=SEEDS[j],module=z,signed_difference=m[cond][j,k]-m[cond][i,k],label_disagreement=float(flip)))
  if len(conditions)==2:
   c0,c1=conditions
   for i,seed in enumerate(SEEDS):
    delta=m[c1][i]-m[c0][i];flip=np.average(P[(seed,c1)][idx]!=P[(seed,c0)][idx],weights=weights0)
    for k,z in enumerate(Z):cross.append(dict(platform=platform,unit=unit,seed=seed,condition0=c0,condition1=c1,module=z,signed_difference=delta[k],label_disagreement=float(flip)))
   k=Z.index('MZ');delta=m[c1][:,k]-m[c0][:,k];noise=np.sqrt(np.mean([(m[c][j,k]-m[c][i,k])**2 for c in conditions for i,j in itertools.combinations(range(len(SEEDS)),2)]));mu=delta.mean();npos=int(sum(delta>1e-12));nneg=int(sum(delta< -1e-12))
   result='finite_control_draw_dominant'if abs(mu)<noise and npos>0 and nneg>0 else 'stable_systematic_shift_dominant'if max(npos,nneg)>=6 and abs(mu)>noise else 'mixed_unresolved'
   decisions.append(dict(platform=platform,unit=unit,module='MZ',mean_paired_shift=mu,min_paired_shift=delta.min(),max_paired_shift=delta.max(),positive_seeds=npos,negative_seeds=nneg,within_condition_RMS=noise,absolute_mean_to_RMS=abs(mu)/noise,decision=result))
def tissue_records(meta,S,P,conditions,platform,endpoint_values):
 for seed in SEEDS:
  for cond in conditions:
   d=meta.copy();d['predicted']=P[(seed,cond)];d['correct']=d.layer==d.predicted
   for k,z in enumerate(Z):d['score_'+z]=S[(seed,cond)][:,k]
   for gene in old.CFG['endpoints']:d[gene]=endpoint_values[gene]
   d['seed']=seed;d['condition']=cond;d['platform']=platform;blocks.append(d)
   for donor,sub in d.groupby('donor'):
    rr=[]
    for region,s in sub.groupby('region'):
     s=s.set_index('layer').loc[LAY];mask=s.predicted.eq('SZ').to_numpy();rr.append({'accuracy':s.correct.mean(),'SZ_recall':float(s.loc['SZ','predicted']=='SZ'),'has_SZ':bool(mask.any()),'contrast_estimable':bool(0<mask.sum()<3)})
     for gene in old.CFG['endpoints']:
      v=s[gene].to_numpy();ep.append(dict(platform=platform,condition=cond,seed=seed,donor=donor,region=region,gene=gene,D_anat=v[0]-v[1:].mean(),D_score=v[mask].mean()-v[~mask].mean()if 0<mask.sum()<3 else np.nan,estimable=bool(0<mask.sum()<3)))
    rr=pd.DataFrame(rr);donrows.append(dict(platform=platform,condition=cond,seed=seed,donor=donor,regions=len(rr),matching=rr.accuracy.mean(),SZ_recall=rr.SZ_recall.mean(),has_SZ_regions=int(rr.has_SZ.sum()),all_regions_NE=bool((~rr.contrast_estimable).all()),donor_contrast_estimable=bool(rr.contrast_estimable.all())))

# Single-cell: saved QC selection and saved Ensembl union, no re-fitting or doublet calls.
print('Reconstructing fixed single-cell input',flush=True)
union=pd.read_csv(V/'单细胞特征对应.csv');genes=pd.Index(union.analysis_symbol,dtype='string');uindex=pd.Index(union.ensembl);qc=pd.read_csv(V/'单细胞QC逐细胞记录.csv');mats=[];metas=[]
for lib in ['normal','OA']:
 f=pd.read_csv(W/(lib+'_features.tsv.gz'),sep='\t',header=None,names=['ensembl','symbol','type']);x=mmread(gzip.open(W/(lib+'_matrix.mtx.gz'),'rb')).T.tocsr();bar=pd.read_csv(W/(lib+'_barcodes.tsv.gz'),sep='\t',header=None)[0];q=qc[qc.library==lib].set_index('barcode').loc[bar].reset_index();keep=q.retained.to_numpy();x=x[keep].astype(float);fmask=f.type.eq('Gene Expression').to_numpy();x=x[:,fmask];f=f[fmask]
 align=sp.csr_matrix((np.ones(len(f)),(np.arange(len(f)),uindex.get_indexer(f.ensembl))),shape=(len(f),len(union)));mats.append((x@align).tocsr());metas.append(q[keep][['GSM','library','barcode']])
X=sp.vstack(mats,format='csr');del mats,x
X=sp.diags(10000/np.asarray(X.sum(axis=1)).ravel())@X;X=X.tocsr();X.data=np.log1p(X.data);meta=pd.concat(metas,ignore_index=True);write(meta,'sc_observation_order.csv');S={};P={};ref=pd.read_csv(V/'单细胞逐细胞比较.csv.gz');assert list(meta.barcode)==list(ref.barcode)
for seed in SEEDS:
 for cond,exc in [('reference',[]),('audit',old.CFG['endpoints'])]:
  tar,c=controls(X,genes,seed,exc,'single_cell',cond);s=old.score(X,genes,tar,c);S[(seed,cond)]=s;P[(seed,cond)]=old.predict(s)
  if seed==42:
   name='faithful'if cond=='reference'else'audit';err=np.max(np.abs(s-ref[[name+'_'+z for z in Z]].to_numpy()));assert err<1e-10 and np.array_equal(P[(seed,cond)],ref[name+'_label']);checks.append({'input':'single_cell '+cond,'max_seed42_error':float(err)})
 print('sc seed',seed,'complete',flush=True)
summarise('single_cell',{lib:np.flatnonzero(meta.library.eq(lib))for lib in ['normal','OA']},np.ones(len(meta)),['reference','audit'],S,P)
np.savez_compressed(A/'sc_scores_and_labels.npz',seeds=SEEDS,conditions=['reference','audit'],scores=np.stack([S[(seed,c)]for seed in SEEDS for c in ['reference','audit']]),labels=np.stack([P[(seed,c)]for seed in SEEDS for c in ['reference','audit']]))
del X,S,P

# Geo-seq: same retained blocks under both background conditions.
print('Geo-seq fixed-input comparisons',flush=True)
a=pd.read_csv(V/'组织块v2样本使用表.csv').sort_values('matrix_column').reset_index(drop=True);count=pd.read_csv(ROOT/'work/GSE254844_processed_counts.txt.gz',sep=r'\s+',index_col=0);assert list(count.columns)==list(a.original_matrix_column)
genes=pd.Index(count.index,dtype='string');x=count.T.to_numpy(dtype=float);X=np.log1p(x/x.sum(axis=1)[:,None]*10000);keep=a.v2_QC_keep.to_numpy();ref=pd.read_csv(V/'组织块v2全部区域层次评分.csv');r=ref.query('branch=="D_QC_and_background" and scheme=="mean_log" and complete_region and donor!="SC1" and layer in ["SZ","MZ","DZ"]').copy();meta=r[['donor','region','layer']].reset_index(drop=True)
arr=[]
for row in meta.itertuples():
 mask=keep&a.analysis_donor.eq(row.donor)&a.region_id.eq(row.region)&a.zone.eq(row.layer);assert mask.any();arr.append(X[np.flatnonzero(mask)].mean(axis=0))
arr=np.vstack(arr);w=meta.groupby('donor').region.transform('nunique').rdiv(1/12).to_numpy();S={};P={}
for seed in SEEDS:
 for cond,bg in [('B',X),('D',X[keep])]:
  tar,c=controls(bg,genes,seed,old.CFG['endpoints'],'GeoSeq',cond);s=old.score(arr,genes,tar,c);S[(seed,cond)]=s;P[(seed,cond)]=old.predict(s)
  if seed==42:
   rn='B_QC_only'if cond=='B'else'D_QC_and_background';r0=ref.query('branch==@rn and scheme=="mean_log"').set_index(['donor','region','layer']).loc[pd.MultiIndex.from_frame(meta)];err=np.max(np.abs(s-r0[['score_'+z for z in Z]].to_numpy()));assert err<1e-10 and np.array_equal(P[(seed,cond)],r0.predicted);checks.append({'input':'GeoSeq '+cond,'max_seed42_error':float(err)})
summarise('GeoSeq',{'OA_donor_weighted':np.arange(len(meta))},w,['B','D'],S,P)
tissue_records(meta,S,P,['B','D'],'GeoSeq',{g:arr[:,genes.get_loc(g)]for g in old.CFG['endpoints']})

# Normal array: audit only, checking whether SZ and NE conclusions persist over the fixed draws.
gm=pd.read_csv(V/'正常分层基因表达_log2RMA.csv.gz',index_col=0);m=pd.read_csv(V/'正常分层样本表.csv');assert list(gm.columns)==list(m.GSM);genes=pd.Index(gm.index,dtype='string');X=gm.T.to_numpy()*np.log(2);meta=m[['donor','region','layer']].copy();S={};P={};r=pd.read_csv(V/'正常分层连续评分与标签.csv').query('mode=="audit"').set_index('GSM').loc[m.GSM]
for seed in SEEDS:
 tar,c=controls(X,genes,seed,old.CFG['endpoints'],'normal_array','audit');s=old.score(X,genes,tar,c);S[(seed,'audit')]=s;P[(seed,'audit')]=old.predict(s)
 if seed==42:
  err=np.max(np.abs(s-r[['score_'+z for z in Z]].to_numpy()));assert err<1e-10 and np.array_equal(P[(seed,'audit')],r.predicted);checks.append({'input':'normal audit','max_seed42_error':float(err)})
summarise('normal_array',{'normal_donor_weighted':np.arange(len(meta))},np.ones(len(meta)),['audit'],S,P)
tissue_records(meta,S,P,['audit'],'normal_array',{g:gm.loc[g].to_numpy()for g in old.CFG['endpoints']})
write(ctrlrows,'actual_controls_all_seeds.csv');write(means,'score_means_by_seed.csv');write(cross,'paired_condition_differences.csv');write(within,'within_condition_seed_pairs.csv');write(donrows,'donor_matching_SZ_NE_by_seed.csv');write(ep,'endpoint_contrasts_by_seed.csv');write(pd.concat(blocks),'tissue_scores_labels_all_seeds.csv');write(decisions,'primary_MZ_attribution.csv')
dd=pd.DataFrame(donrows);s=dd.groupby(['platform','condition','seed']).agg(matching=('matching','mean'),SZ_recall=('SZ_recall','mean'),donors_all_NE=('all_regions_NE','sum'),donors_estimable=('donor_contrast_estimable','sum')).reset_index();write(s,'tissue_seed_summary.csv')
# Fixed seed42 three-module diagnostic from saved outputs.
tri=[]
for platform,cond in [('normal_array','audit'),('GeoSeq','D')]:
 d=pd.concat(blocks).query('platform==@platform and condition==@cond and seed==42').copy();sc=d[['score_'+z for z in LAY]].to_numpy();order=np.argsort(sc,axis=1);ix=np.arange(len(d));d['pred3']=np.where(sc[ix,order[:,-1]]-sc[ix,order[:,-2]]<=1e-12,'Ambiguous',np.array(LAY)[order[:,-1]])
 for donor,sub in d.groupby('donor'):
  for typ,col in [('four_modules','predicted'),('three_modules','pred3')]:
   rr=[]
   for region,ss in sub.groupby('region'):
    mask=ss[col]=='SZ';rr.append([(ss[col]==ss.layer).mean(),float(ss.loc[ss.layer=='SZ',col].iloc[0]=='SZ'),bool(0<mask.sum()<len(ss))])
   rr=np.array(rr);tri.append(dict(platform=platform,donor=donor,classes=typ,matching=rr[:,0].mean(),SZ_recall=rr[:,1].mean(),donor_contrast_estimable=bool(rr[:,2].all())))
write(tri,'three_module_diagnostic_seed42.csv')
record={'elapsed_seconds':time.perf_counter()-T,'seeds':SEEDS,'seed42_agreement':checks,'plan_sha256':cfg['plan_sha256'],'scope':'seven seeds, three fixed data roles, no thresholds or genes changed'}
(A/'run_record.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8');print(pd.DataFrame(decisions).to_string(index=False));print(s.to_string(index=False));print(pd.DataFrame(tri).groupby(['platform','classes'])[['matching','SZ_recall','donor_contrast_estimable']].mean().to_string());print(json.dumps(record))
