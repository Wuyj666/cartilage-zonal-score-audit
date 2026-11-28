from pathlib import Path
import pandas as pd,numpy as np,json,shutil,hashlib
R=Path.cwd();O=R/'outputs/OA01_论文修订_2026-11-20';P=R/'outputs/OA01_论文初稿_2026-11-19';A=O/'analysis'
d=pd.read_csv(A/'paired_condition_differences.csv').query('module=="MZ"');w=pd.read_csv(A/'within_condition_seed_pairs.csv').query('module=="MZ"');t=pd.read_csv(A/'donor_matching_SZ_NE_by_seed.csv');rows=[]
for keys,s in d.groupby(['platform','unit']):
 z=w[(w.platform==keys[0])&(w.unit==keys[1])]
 rows.append(dict(platform=keys[0],unit=keys[1],cross_flip_mean=s.label_disagreement.mean(),cross_flip_min=s.label_disagreement.min(),cross_flip_max=s.label_disagreement.max(),within_flip_mean=z.label_disagreement.mean(),within_flip_min=z.label_disagreement.min(),within_flip_max=z.label_disagreement.max()))
pd.DataFrame(rows).to_csv(A/'label_variation_summary.csv',index=False,encoding='utf-8-sig')
rob=t.groupby(['platform','condition','donor']).agg(seeds=('seed','count'),seeds_with_SZ=('has_SZ_regions',lambda s:int((s>0).sum())),seeds_all_NE=('all_regions_NE','sum'),seeds_donor_estimable=('donor_contrast_estimable','sum'),min_matching=('matching','min'),max_matching=('matching','max')).reset_index()
rob.to_csv(A/'donor_robustness_summary.csv',index=False,encoding='utf-8-sig')
q=pd.read_csv(A/'tissue_scores_labels_all_seeds.csv');peaks=[]
for key,s in q.groupby(['platform','condition','seed','donor','region']):
 s=s.set_index('layer').loc[['SZ','MZ','DZ']]
 for z in ['SZ','MZ','DZ']:
  peaks.append(dict(zip(['platform','condition','seed','donor','region'],key),module=z,peak=bool(s.loc[z,'score_'+z]>s.loc[s.index!=z,'score_'+z].max()+1e-12),correct=bool(s.loc[z,'predicted']==z)))
pd.DataFrame(peaks).to_csv(A/'layer_peak_diagnostics_all_seeds.csv',index=False,encoding='utf-8-sig')
checks=[]
for key,s in q.groupby(['platform','condition','seed','donor']):
 saved=t[(t.platform==key[0])&(t.condition==key[1])&(t.seed==key[2])&(t.donor.astype(str)==str(key[3]))].iloc[0]
 assert np.isclose((s.layer==s.predicted).mean(),saved.matching)
 assert bool((s.predicted!='SZ').all())==bool(saved.all_regions_NE)
 checks.append(key)
assert (q.query('platform=="GeoSeq"').predicted!='SZ').all()
ctrl=pd.read_csv(A/'actual_controls_all_seeds.csv');assert not ctrl.query('condition!="reference"').gene.isin(['MMP13','ADAMTS5']).any()
(A/'summary_checks.json').write_text(json.dumps({'donor_seed_condition_checks':len(checks),'OA_SZ_absent_all_rows':True,'audit_controls_exclude_endpoints':True},indent=2),encoding='utf-8')
# Public-package exports previously carried forward by the manuscript-copying block.
# Export newly calculated controls and the frozen target configuration instead.
V=R/'outputs/OA01_正式验证_v2_2026-11-18'
T=O/'source_tables';T.mkdir(parents=True,exist_ok=True)
for name in ['单细胞实际控制基因.csv','正常分层控制基因.csv','组织块两种背景控制基因.csv']:
 shutil.copy2(V/name,T/name)
cfg=json.loads((V/'验证参数_v2.json').read_text(encoding='utf-8'))
pd.DataFrame([{'module':z,'gene':g} for z,genes in cfg['gene_sets'].items() for g in genes]).to_csv(T/'S_published_target_genes.csv',index=False,encoding='utf-8-sig')
