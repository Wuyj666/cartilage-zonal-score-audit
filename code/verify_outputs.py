"""Compare regenerated tables and score arrays with the immutable expected results."""
from pathlib import Path
import json
import pandas as pd
import numpy as np

PKG=Path(__file__).resolve().parents[1];ROOT=Path.cwd();OUT=ROOT/'verification';OUT.mkdir(exist_ok=True)
targets={'v2':ROOT/'outputs/OA01_正式验证_v2_2026-11-18',
         'analysis':ROOT/'outputs/OA01_论文修订_2026-11-20/analysis',
         'source_tables':ROOT/'outputs/OA01_论文修订_2026-11-20/source_tables'}
rows=[]
for kind,target in targets.items():
    for p in sorted((PKG/'expected'/kind).iterdir()):
        dest=target/p.name;status='pass';error='';maxerr=0.0;nr=0;nc=0
        try:
            if p.suffix=='.npz':
                a=np.load(p);b=np.load(dest);assert a.files==b.files
                for k in a.files:
                    assert a[k].shape==b[k].shape
                    if np.issubdtype(a[k].dtype,np.number):
                        np.testing.assert_allclose(a[k],b[k],rtol=0,atol=1e-12,equal_nan=True)
                        finite=np.isfinite(a[k])&np.isfinite(b[k]);maxerr=max(maxerr,float(np.max(np.abs(a[k][finite]-b[k][finite]),initial=0)))
                    else:np.testing.assert_array_equal(a[k],b[k])
                nr=len(a.files)
            else:
                a=pd.read_csv(p);b=pd.read_csv(dest);nr,nc=a.shape
                assert list(a.columns)==list(b.columns),'Column names/order differ'
                assert a.shape==b.shape,'Table shape differs'
                for col in a.columns:
                    x=a[col];y=b[col]
                    np.testing.assert_array_equal(x.isna(),y.isna())
                    if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y) and not pd.api.types.is_bool_dtype(x):
                        xx=x.to_numpy(dtype=float);yy=y.to_numpy(dtype=float)
                        np.testing.assert_allclose(xx,yy,rtol=0,atol=1e-12,equal_nan=True,err_msg=col)
                        valid=np.isfinite(xx)&np.isfinite(yy);maxerr=max(maxerr,float(np.max(np.abs(xx[valid]-yy[valid]),initial=0)))
                    else:np.testing.assert_array_equal(x.fillna('<MISSING>').astype(str),y.fillna('<MISSING>').astype(str),err_msg=col)
        except Exception as e:status='FAIL';error=str(e)[:1200]
        rows.append(dict(group=kind,file=p.name,status=status,rows=nr,columns=nc,max_absolute_numeric_difference=maxerr,error=error))
df=pd.DataFrame(rows);df.to_csv(OUT/'table_comparison.csv',index=False,encoding='utf-8-sig')
# Explicit manuscript anchors complement file equality.
a=targets['analysis'];d=pd.read_csv(a/'primary_MZ_attribution.csv');r=pd.read_csv(a/'donor_robustness_summary.csv')
g=r[r.platform=='GeoSeq'];checks={'OA_donor_conditions':len(g),'OA_SZ_absent_all_7_seeds':bool((g.seeds_with_SZ==0).all()),'OA_contrasts_NE_all_7_seeds':bool((g.seeds_all_NE==7).all())}
figs=ROOT/'outputs/OA01_论文修订_2026-11-20/figures'
checks['15_figure_files_exist']=all((figs/f'Figure_{i}.{ext}').is_file() for i in ['1','2','3','4','S1_seed42'] for ext in ['png','pdf','svg'])
summary={'comparison_files':len(df),'passed':int((df.status=='pass').sum()),'failed':int((df.status!='pass').sum()),'absolute_tolerance':1e-12,'relative_tolerance':0,'max_absolute_numeric_difference':float(df.max_absolute_numeric_difference.max()),'anchors':checks,'scope':'Recomputed v2, identifier comparison, seven-seed analysis, figure source tables and score arrays; chronological run metadata and image binary hashes excluded.'}
(OUT/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary,indent=2))
if summary['failed'] or not all(v for k,v in checks.items() if k!='OA_donor_conditions'):raise SystemExit(1)
