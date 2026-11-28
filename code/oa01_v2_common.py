from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp,json,hashlib
import os
ROOT=Path(os.environ.get('OA01_WORKSPACE',str(Path.cwd()))).resolve();OUT=Path(os.environ.get('OA01_V2_OUTPUT',str(ROOT/'outputs/OA01_正式验证_v2_2026-11-18'))).resolve();WORK=ROOT/'work/oa01_v2_20261118'
CFG=json.loads((OUT/'验证参数_v2.json').read_text(encoding='utf-8'))
assert hashlib.sha256((OUT/'验证方案_v2.md').read_bytes()).hexdigest()==CFG['plan_sha256']
SETS=CFG['gene_sets'];ZONES=list(SETS);LAYERS=['SZ','MZ','DZ']
def mean(x,axis):return np.asarray(x.mean(axis=axis)).ravel()
def get_controls(X,genes,exclude=()):
    genes=pd.Index(genes,dtype='string');pool=genes[~genes.isin(exclude)]
    avg=pd.Series(mean(X[:,genes.get_indexer(pool)],0),index=pool)
    n=int(np.round(len(avg)/(CFG['n_bins']-1)));cuts=avg.rank(method='min')//n
    ctrls={};targets={}
    for z,gs in SETS.items():
        targets[z]=pd.Index(gs).intersection(genes);assert len(targets[z])
        np.random.seed(CFG['seed']);cc=pd.Index([],dtype='string')
        for cut in np.unique(cuts.loc[targets[z]]):
            r=cuts[cuts==cut].index
            if len(r)>CFG['ctrl_size']:r=r.to_series().sample(CFG['ctrl_size']).index
            cc=cc.union(r.difference(targets[z]))
        assert len(cc);ctrls[z]=cc
    return targets,ctrls
def score(X,genes,targets,ctrls):
    genes=pd.Index(genes)
    return np.column_stack([mean(X[:,genes.get_indexer(targets[z])],1)-mean(X[:,genes.get_indexer(ctrls[z])],1)for z in ZONES])
def predict(s):
    idx=np.argsort(s,axis=1);top=idx[:,-1];second=idx[:,-2];n=np.arange(len(s))
    return np.where(np.abs(s[n,top]-s[n,second])<=1e-12,'Ambiguous',np.array(ZONES)[top])
def write(df,name):df.to_csv(OUT/name,index=False,encoding='utf-8-sig')
def ctrl_table(ctrls,context):return pd.DataFrame([dict(context,score=z,gene=g)for z,gs in ctrls.items()for g in gs])
def endpoint_rows(blocks,context):
    rows=[]
    for region,s in blocks.groupby('region'):
        if not set(LAYERS).issubset(set(s.layer)):continue
        s=s.set_index('layer').loc[LAYERS].reset_index();mask=(s.predicted=='SZ').to_numpy()
        for gene in CFG['endpoints']:
            L=s[gene].to_numpy();E=np.expm1(L)
            rows.append(dict(context,donor=s.donor.iloc[0],region=region,gene=gene,D_anat=L[0]-L[1:].mean(),D_score=L[mask].mean()-L[~mask].mean()if 0<sum(mask)<3 else np.nan,F_anat=E[0]/sum(E)if sum(E)>0 else np.nan,F_score=E[mask].sum()/sum(E)if sum(E)>0 else np.nan,SZ_layers=int(sum(mask))))
    return rows
def diagnostics(blocks,context):
    rows=[]
    for region,s in blocks.groupby('region'):
        if not set(LAYERS).issubset(set(s.layer)):continue
        s=s.set_index('layer').loc[LAYERS]
        for i,z in enumerate(LAYERS):
            v=s['score_'+z].to_numpy();own=v[i];other=np.delete(v,i)
            pred=s.loc[z,'predicted']
            rows.append(dict(context,donor=s.donor.iloc[0],region=region,layer=z,within_module_margin=own-other.max(),within_module_mean_contrast=own-other.mean(),within_module_peak=bool(own>other.max()+1e-12),within_module_tie=bool(abs(own-other.max())<=1e-12),assigned=pred,cross_module_correct=bool(pred==z),cross_module_margin=float(s.loc[z,'score_'+z]-max(s.loc[z,'score_'+zz]for zz in ZONES if zz!=z))))
    return rows
