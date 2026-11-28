"""Download public inputs; skip verified files and reject unverified replacements."""
from pathlib import Path
import argparse,hashlib,json,urllib.request

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--dest',type=Path,required=True)
    args=ap.parse_args();args.dest.mkdir(parents=True,exist_ok=True)
    items=json.loads((Path(__file__).resolve().parent/'input_manifest.json').read_text())
    for item in items:
        p=args.dest/item['filename']
        if p.exists():
            if digest(p)!=item['sha256']:raise SystemExit('Existing input differs from frozen hash: '+str(p))
            print('Verified existing '+p.name);continue
        tmp=p.with_name(p.name+'.partial')
        with urllib.request.urlopen(item['url'],timeout=120) as response,tmp.open('wb') as f:
            while b:=response.read(1024*1024):f.write(b)
        if digest(tmp)!=item['sha256']:raise SystemExit('Downloaded bytes differ from frozen input. Review source/annotation update; retained '+str(tmp))
        tmp.rename(p);print('Downloaded and verified '+p.name)
if __name__=='__main__':main()
