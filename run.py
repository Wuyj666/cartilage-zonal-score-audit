"""Recompute the frozen OA01 analysis in a new directory, then verify outputs."""
from pathlib import Path
import argparse, hashlib, json, os, shutil, subprocess, sys, time, platform

PACKAGE=Path(__file__).resolve().parent
V2='outputs/OA01_正式验证_v2_2026-11-18'
V3='outputs/OA01_论文修订_2026-11-20'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def copy(src,dst):
    dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,required=True,help='Directory with the nine manifest inputs')
    ap.add_argument('--output',type=Path,required=True,help='New or empty run directory')
    args=ap.parse_args();inputs=args.inputs.resolve();root=args.output.resolve()
    if root.exists() and any(root.iterdir()):raise SystemExit('Output must be new or empty; previous results are never overwritten.')
    manifest=json.loads((PACKAGE/'input_manifest.json').read_text())
    for item in manifest:
        p=inputs/item['filename']
        if not p.is_file() or sha(p)!=item['sha256']:raise SystemExit('Missing or changed input: '+str(p))
    root.mkdir(parents=True,exist_ok=True);v=root/V2;out=root/V3;w=root/'work/oa01_v2_20261118'
    for p in [v,out/'analysis',out/'figures',root/'logs']:p.mkdir(parents=True,exist_ok=True)
    for item in manifest:copy(inputs/item['filename'],root/item['run_path'])
    for p in (PACKAGE/'metadata').iterdir():
        if p.suffix in ['.json','.txt']:copy(p,w/p.name)
    copy(PACKAGE/'metadata/GeoSeq_sample_mapping.csv',root/'outputs/OA01_定题预研究_2026-11-18/样本使用表_124行.csv')
    for p in (PACKAGE/'expected/prestudy').iterdir():copy(p,root/'outputs/OA01_定题预研究_2026-11-18'/p.name)
    for p in (PACKAGE/'frozen').iterdir():
        if '_v2' in p.name:copy(p,v/p.name)
        if '_v3' in p.name:copy(p,out/p.name)
    shutil.copytree(PACKAGE/'third_party/scrublet',w/'vendor/scrublet')
    env=os.environ.copy();env['OA01_WORKSPACE']=str(root);env['OA01_V2_OUTPUT']=str(v)
    env['PYTHONIOENCODING']='utf-8';env['MPLBACKEND']='Agg'
    record={'started_at':time.strftime('%Y-%m-%dT%H:%M:%S%z'),'python':sys.version,'platform':platform.platform(),
            'environment_scope':'Independent output directory; existing installed scientific Python environment.',
            'package':str(PACKAGE),'inputs':str(inputs),'output':str(root),'steps':[]}
    import importlib.metadata as md
    record['versions']={x:md.version(x) for x in ['numpy','pandas','scipy','matplotlib','scikit-learn','scikit-image','threadpoolctl']}
    record['versions']['scrublet']='0.2.3 (bundled source)'
    def run(script,label=None,override=None):
        label=label or script.removesuffix('.py');e=env.copy();e.update(override or {})
        t=time.perf_counter();log=root/'logs'/f'{label}.log'
        print('Running '+label,flush=True)
        with log.open('w',encoding='utf-8') as f:
            p=subprocess.run([sys.executable,str(PACKAGE/'code'/script)],cwd=root,env=e,stdout=f,stderr=subprocess.STDOUT)
        record['steps'].append({'step':label,'returncode':p.returncode,'seconds':time.perf_counter()-t,'log':str(log.relative_to(root))})
        (root/'run_manifest.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
        if p.returncode:raise RuntimeError(f'{label} failed; see {log}')
    # Reconstruct the documented identifier-only comparison, separately from the frozen corrected run.
    pre=root/'pre_identifier_correction';pre.mkdir()
    for p in v.iterdir():
        if p.is_file():copy(p,pre/p.name)
    alias=json.loads((pre/'验证参数_v2.1_标识勘误.json').read_text(encoding='utf-8'))
    alias['aliases_addition']={}
    (pre/'验证参数_v2.1_标识勘误.json').write_text(json.dumps(alias,ensure_ascii=False,indent=2),encoding='utf-8')
    record['pre_identifier_override']='aliases_addition={} in separate pre_identifier_correction output; original frozen files unchanged'
    run('oa01_v2_array.py','array_pre_identifier_correction',{'OA01_V2_OUTPUT':str(pre)})
    run('oa01_v2_array.py')
    import pandas as pd
    before=pd.read_csv(pre/'正常分层逐供者表现.csv');after=pd.read_csv(v/'正常分层逐供者表现.csv')
    before.merge(after,on=['mode','donor'],suffixes=('_before_LHFP','_corrected')).to_csv(v/'正常分层标识更正前后对照.csv',index=False,encoding='utf-8-sig')
    run('oa01_v2_sc.py');run('oa01_v2_bulk.py')
    run('oa01_revision_analyze.py');run('oa01_revision_summarize.py')
    run('oa01_revision_figures.py');run('oa01_revision_multiseed_figure.py')
    run('verify_outputs.py')
    record['finished_at']=time.strftime('%Y-%m-%dT%H:%M:%S%z')
    record['all_steps_passed']=True
    (root/'run_manifest.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
    print('Completed. See '+str(root/'verification/summary.json'),flush=True)
if __name__=='__main__':main()
