import sys,time,json,hashlib,gzip,gc,platform
from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp
from scipy.io import mmread
from threadpoolctl import threadpool_limits
from oa01_v2_common import *
sys.stdout.reconfigure(encoding='utf-8');sys.path.insert(0,str(WORK/'vendor'))
import scrublet
T=time.perf_counter();frames=[];qs=[];mats=[];feats=[];cellmeta=[]
for kind,gsm in CFG['sc_donors'].items():
    print('reading',kind,flush=True)
    f=pd.read_csv(WORK/(kind+'_features.tsv.gz'),sep='\t',header=None,names=['ensembl','symbol','type'])
    x=mmread(gzip.open(WORK/(kind+'_matrix.mtx.gz'),'rb')).T.tocsr();assert x.shape[1]==len(f)
    bar=pd.read_csv(WORK/(kind+'_barcodes.tsv.gz'),sep='\t',header=None)[0];assert len(bar)==x.shape[0]
    assert f.ensembl.is_unique
    types=f.type.eq('Gene Expression').to_numpy();x=x[:,types];f=f[types].reset_index(drop=True)
    total=mean(x,1)*x.shape[1];ng=x.getnnz(axis=1);mt=np.asarray(x[:,f.symbol.str.startswith('MT-').to_numpy()].sum(axis=1)).ravel()/np.maximum(total,1)
    mask=(ng>=200)&(ng<=6000)&(mt<.2)&(total>0)
    q=pd.DataFrame({'GSM':gsm,'library':kind,'barcode':bar,'n_genes':ng,'total_UMI':total.astype(int),'mito_fraction':mt,'basic_QC':mask})
    xb=x[mask].astype(np.float64);del x;gc.collect()
    print('QC',kind,xb.shape,'scrublet start',flush=True)
    with threadpool_limits(limits=4):
        scr=scrublet.Scrublet(xb,random_state=42)
        ds,pred=scr.scrub_doublets(use_approx_neighbors=False,verbose=False)
    valid=pred is not None and len(pred)==xb.shape[0]
    pred=np.asarray(pred,dtype=bool)if valid else np.zeros(xb.shape[0],dtype=bool)
    q['doublet_score']=np.nan;q['doublet_prediction']=pd.Series([None]*len(q),dtype=object)
    q.loc[mask,'doublet_score']=ds;q.loc[mask,'doublet_prediction']=pred
    keep=np.zeros(len(q),dtype=bool);keep[np.flatnonzero(mask)[~pred]]=True;q['retained']=keep
    qs.append({'GSM':gsm,'library':kind,'original_cells':len(q),'basic_QC_cells':int(mask.sum()),'doublets_removed':int(pred.sum()),'retained_cells':int(keep.sum()),'scrublet_threshold':float(getattr(scr,'threshold_',np.nan)),'auto_threshold_valid':bool(valid),'expected_doublet_rate':.1,'nearest_neighbors':'exact','random_state':42})
    frames.append(q);mats.append(xb[~pred].tocsr());feats.append(f)
    cellmeta.append(q[keep][['GSM','library','barcode']].copy());del xb,scr;gc.collect()
    print('retained',kind,keep.sum(),flush=True)
# Union by original Ensembl ID, preserving first dataset symbol.
union=pd.concat(feats,ignore_index=True).drop_duplicates('ensembl',keep='first').reset_index(drop=True)
symbols=[];seen=set()
for sym in union.symbol:
    name=sym;k=1
    while name in seen:name=f'{sym}-{k}';k+=1
    symbols.append(name);seen.add(name)
union['analysis_symbol']=symbols;genes=pd.Index(symbols,dtype='string');write(union,'单细胞特征对应.csv')
uindex=pd.Index(union.ensembl);aligned=[]
for x,f in zip(mats,feats):
    mapping=sp.csr_matrix((np.ones(len(f)),(np.arange(len(f)),uindex.get_indexer(f.ensembl))),shape=(len(f),len(union)))
    aligned.append((x@mapping).tocsr())
X=sp.vstack(aligned,format='csr');del mats,aligned;gc.collect()
total=np.asarray(X.sum(axis=1)).ravel();X=sp.diags(10000/total)@X;X=X.tocsr();X.data=np.log1p(X.data)
meta=pd.concat(cellmeta,ignore_index=True);assert len(meta)==X.shape[0]
outcomes={};controls={};coverage=[]
for mode,exclude in [('faithful',[]),('audit',CFG['endpoints'])]:
    tar,ctrl=get_controls(X,genes,exclude);s=score(X,genes,tar,ctrl);pred=predict(s)
    outcomes[mode]=(s,pred);controls[mode]=ctrl
    for z in ZONES:coverage.append({'platform':'GSE220243_two_libraries','mode':mode,'score':z,'expected':len(SETS[z]),'present':len(tar[z]),'missing':';'.join(set(SETS[z])-set(tar[z]))})
    for j,z in enumerate(ZONES):meta[mode+'_'+z]=s[:,j]
    meta[mode+'_label']=pred
meta['label_changed']=meta.faithful_label!=meta.audit_label
write(pd.concat([ctrl_table(cc,{'mode':mode})for mode,cc in controls.items()],ignore_index=True),'单细胞实际控制基因.csv')
meta.to_csv(OUT/'单细胞逐细胞比较.csv.gz',index=False,compression='gzip')
write(pd.concat(frames,ignore_index=True),'单细胞QC逐细胞记录.csv');write(pd.DataFrame(qs),'单细胞QC汇总.csv');write(pd.DataFrame(coverage),'单细胞基因覆盖.csv')
stats=[];fractions=[]
for lib,idx in meta.groupby('library').groups.items():
    v=np.asarray(idx);diff=outcomes['audit'][0][v]-outcomes['faithful'][0][v]
    for j,z in enumerate(ZONES):stats.append({'library':lib,'module':z,'cells':len(v),'mean_absolute_difference':np.abs(diff[:,j]).mean(),'max_absolute_difference':np.abs(diff[:,j]).max(),'signed_mean_difference':diff[:,j].mean(),'label_change_fraction':meta.loc[v,'label_changed'].mean()})
    for mode in outcomes:
        for label in ZONES+['Ambiguous']:fractions.append({'library':lib,'mode':mode,'label':label,'n_cells':int(sum(meta.loc[v,mode+'_label']==label)),'fraction':float(np.mean(meta.loc[v,mode+'_label']==label))})
ct=[]
for z in ZONES:
    f=set(controls['faithful'][z]);a=set(controls['audit'][z]);ct.append({'module':z,'faithful_n':len(f),'audit_n':len(a),'jaccard':len(f&a)/len(f|a),'faithful_endpoint_controls':';'.join(f&set(CFG['endpoints'])),'audit_endpoint_controls':';'.join(a&set(CFG['endpoints']))})
write(pd.DataFrame(stats),'单细胞实现差异.csv');write(pd.DataFrame(fractions),'单细胞标签比例_非解剖验证.csv');write(pd.DataFrame(ct),'单细胞控制集差异.csv')
run={'elapsed_seconds':time.perf_counter()-T,'shape':list(X.shape),'nnz':int(X.nnz),'sparse_bytes':X.data.nbytes+X.indices.nbytes+X.indptr.nbytes,'python':platform.python_version(),'scrublet':'0.2.3','plan_sha256':CFG['plan_sha256'],'code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(OUT/'单细胞运行记录.json').write_text(json.dumps(run,indent=2),encoding='utf-8')
print(pd.DataFrame(qs).to_string(index=False));print(pd.DataFrame(stats).to_string(index=False));print(pd.DataFrame(fractions).to_string(index=False));print(pd.DataFrame(ct).to_string(index=False));print(run)
