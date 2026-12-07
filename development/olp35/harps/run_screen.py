"""Execute the frozen corrected OLP-3.4 detector on reconstructed historical stars."""
import argparse,hashlib,json,os,platform,sys,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
CORE=HERE.parents[1]/'olp34'
sys.path.insert(0,str(CORE))
from real_harps import compute,N_REF,N_CAL,ALPHA

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def job(root,item):
    begin=time.time()
    try:
        r=compute(root,item);r['status']='complete';return r
    except Exception as ex:
        return dict(**item,status='failed',error=repr(ex),runtime_seconds=time.time()-begin)

def run(prepared,out,workers,limit=None):
    out.mkdir(parents=True,exist_ok=True)
    prep=json.loads((prepared/'preparation.json').read_text());protocol=json.loads((HERE/'protocol.json').read_text())
    if prep['protocol_sha256']!=sha(HERE/'protocol.json'):raise ValueError('Preparation protocol differs from current protocol')
    link=prepared/'stars'
    if not link.exists():link.symlink_to((prepared/'scan').resolve(),target_is_directory=True)
    selected=[]
    for r in prep['stars']:
        if not r['eligible']:continue
        selected.append({k:r[k] for k in ['target','pool','role','host','historical_kept','full_nights','scan_nights','thinned']})
        selected[-1]['suffix']=''
    if limit is not None:selected=selected[:limit]
    manifest=dict(protocol_sha256=sha(HERE/'protocol.json'),preparation_sha256=sha(prepared/'preparation.json'),
        source_hashes={p.name:sha(p)for p in [Path(__file__),CORE/'real_harps.py',CORE/'nested.py',CORE/'full_library.py']},
        python=sys.version,platform=platform.platform(),numpy=np.__version__,pandas=pd.__version__,n_ref=N_REF,n_cal=N_CAL,
        alpha=ALPHA,workers=workers,selected=selected,selection_count=len(selected))
    (out/'run_manifest.json').write_text(json.dumps(manifest,indent=2))
    completed=[];begin=time.time()
    previous=out/'screen_results.json'
    if previous.exists():
        old=json.loads(previous.read_text())
        for r in old['completed']:
            path=prepared/'scan'/(r['target']+'.npz')
            if r.get('status')=='complete' and path.exists() and r.get('npz_sha256')==sha(path):completed.append(r)
        (out/'run_manifest_before_resume.json').write_text(json.dumps(old['manifest'],indent=2))
    done={r['target'] for r in completed}
    with ProcessPoolExecutor(max_workers=workers)as pool:
        futures={pool.submit(job,prepared,s):s for s in selected if s['target']not in done}
        for fut in as_completed(futures):
            r=fut.result();completed.append(r)
            (out/'screen_results.json').write_text(json.dumps(dict(manifest=manifest,completed=sorted(completed,key=lambda r:r['target']),elapsed_seconds=time.time()-begin),indent=2,allow_nan=False))
            print(r['status'],len(completed),len(selected),r['target'],r.get('n'),round(r['runtime_seconds'],1),r.get('error',''),flush=True)
    pd.DataFrame([{k:v for k,v in r.items()if k!='rows'}for r in completed]).to_csv(out/'star_results.csv',index=False)
    rows=[row for r in completed if r['status']=='complete'for row in r['rows']]
    pd.DataFrame(rows).to_csv(out/'all_peaks.csv',index=False)
    print('DONE',len(completed),'SECONDS',time.time()-begin,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--prepared',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=3);p.add_argument('--limit',type=int);a=p.parse_args();run(a.prepared,a.out,a.workers,a.limit)
