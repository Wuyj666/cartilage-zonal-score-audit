import sys,gzip,io,json,re,time
import numpy as np,pandas as pd
from oa01_v2_common import *
sys.stdout.reconfigure(encoding='utf-8');T=time.perf_counter()
alias_patch=json.loads((OUT/'验证参数_v2.1_标识勘误.json').read_text(encoding='utf-8'))
aliases=dict(CFG['aliases'],**alias_patch['aliases_addition'])
official=json.loads((WORK/'LHFPL6_hgnc.json').read_text())['response']['docs'][0]
assert 'LHFP' in official['prev_symbol'] and official['symbol']=='LHFPL6'
raw=gzip.open(ROOT/'work/GSE39795_series_matrix.txt.gz','rt').read()
tab=raw.split('!series_matrix_table_begin',1)[1].split('!series_matrix_table_end',1)[0].strip()
m=pd.read_csv(io.StringIO(tab),sep='\t',index_col=0);m.index=m.index.astype(str)
meta={}
for line in raw.splitlines():
    if line.startswith(('!Sample_geo_accession','!Sample_source_name_ch1','!Sample_title')):
        k=line.split('\t')[0];meta[k]=[x.strip('"')for x in line.split('\t')[1:]]
samples=[]
for gsm,src in zip(meta['!Sample_geo_accession'],meta['!Sample_source_name_ch1']):
    donor=re.search(r'donor (\d+)',src)[1];zone={'deep':'DZ','middle':'MZ','superficial':'SZ'}[re.search(r'cartilage, (\w+) zone',src)[1]]
    samples.append({'GSM':gsm,'donor':donor,'region':donor,'layer':zone,'source':src})
samples=pd.DataFrame(samples).set_index('GSM').loc[m.columns].rename_axis('GSM').reset_index();write(samples,'正常分层样本表.csv')
records=[];started=False
with (WORK/'GPL6244.txt').open(encoding='utf-8')as f:
    for line in f:
        if line.startswith('!platform_table_begin'):started=True;header=next(f).strip().split('\t');idx=header.index('gene_assignment');continue
        if line.startswith('!platform_table_end'):break
        if not started:continue
        vals=line.rstrip('\n').split('\t');pid=vals[0];assignment=vals[idx]
        syms=set()
        for annotation in assignment.split(' /// '):
            fields=annotation.split(' // ')
            if len(fields)>1 and fields[1].strip()not in ['','---']:syms.add(aliases.get(fields[1].strip(),fields[1].strip()))
        status='unique_symbol'if len(syms)==1 else ('ambiguous_symbols'if len(syms)>1 else 'unannotated')
        records.append({'probe_id':pid,'symbols':';'.join(sorted(syms)),'status':status,'in_processed_matrix':pid in m.index,'gene':next(iter(syms))if len(syms)==1 else ''})
mapping=pd.DataFrame(records);write(mapping,'GPL6244探针映射与弃用原因.csv')
usable=mapping[(mapping.status=='unique_symbol')&mapping.in_processed_matrix]
assert usable.probe_id.is_unique
gm=m.loc[usable.probe_id].copy();gm['gene']=usable.gene.to_numpy();gm=gm.groupby('gene',sort=True).median()
gm.to_csv(OUT/'正常分层基因表达_log2RMA.csv.gz',compression='gzip')
genes=pd.Index(gm.index,dtype='string');X=gm.T.to_numpy()*np.log(2)
coverage=[]
for z,gs in SETS.items():
    for g in gs:
        match=mapping[mapping.symbols.str.split(';').apply(lambda x:g in x)]
        status='available'if g in genes else ('no_platform_annotation'if len(match)==0 else 'ambiguous_annotation'if not any(match.status=='unique_symbol')else 'absent_from_filtered_matrix')
        coverage.append({'score':z,'gene':g,'status':status,'platform_probes':';'.join(match.probe_id),'unambiguous_matrix_probes':';'.join(match[(match.status=='unique_symbol')&match.in_processed_matrix].probe_id)})
write(pd.DataFrame(coverage),'正常分层评分基因覆盖.csv')
bs=[];ctrls=[];ds=[];diagn=[];ep=[]
for mode,exclude in [('faithful',[]),('audit',CFG['endpoints'])]:
    tar,ctrl=get_controls(X,genes,exclude);s=score(X,genes,tar,ctrl);pred=predict(s)
    b=samples.copy();b['mode']=mode;b['predicted']=pred;b['correct']=b.layer==pred
    for j,z in enumerate(ZONES):b['score_'+z]=s[:,j]
    bs.append(b);ctrls.append(ctrl_table(ctrl,{'mode':mode}));diagn+=diagnostics(b,{'platform':'normal_array','mode':mode})
    for donor,sub in b.groupby('donor'):ds.append({'mode':mode,'donor':donor,'balanced_accuracy':sub.correct.mean(),'CZ_rate':(sub.predicted=='CZ').mean()})
    for donor,sub in b.groupby('donor'):
        sub=sub.set_index('layer').loc[LAYERS]
        mask=(sub.predicted=='SZ').to_numpy()
        for gene in CFG['endpoints']:
            if gene not in gm.index:continue
            v=gm.loc[gene,sub.GSM].to_numpy()
            ep.append({'mode':mode,'donor':donor,'gene':gene,'scale':'log2 RMA probe signal; no transcript-share estimate','D_anat_log2':v[0]-v[1:].mean(),'D_score_log2':v[mask].mean()-v[~mask].mean()if 0<sum(mask)<3 else np.nan,'SZ_layers':int(sum(mask))})
write(pd.concat(bs),'正常分层连续评分与标签.csv');write(pd.DataFrame(ds),'正常分层逐供者表现.csv');write(pd.concat(ctrls),'正常分层控制基因.csv');write(pd.DataFrame(diagn),'正常分层探索性诊断.csv');write(pd.DataFrame(ep),'正常分层终点对比_log2RMA.csv')
run={'input_probes':len(m),'unambiguous_retained_probes':len(usable),'genes_after_probe_median':len(gm),'samples':len(samples),'input_scale':'log2 RMA; lowest 30% variance probes previously removed','scoring_scale':'log2 RMA times ln(2)','elapsed_seconds':time.perf_counter()-T,'coverage_summary':pd.DataFrame(coverage).groupby(['score','status']).size().to_dict().__str__()}
(OUT/'正常分层运行记录.json').write_text(json.dumps(run,indent=2),encoding='utf-8')
print(run);print(pd.DataFrame(ds).to_string(index=False));print(pd.DataFrame(coverage).query('status!="available"').to_string(index=False));print(pd.DataFrame(diagn).groupby(['mode','layer'])[['within_module_peak','cross_module_correct']].mean().to_string())
