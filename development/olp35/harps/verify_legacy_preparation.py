"""Independent raw-input recount of the recovered historical preparation code.

Only listed historical targets are converted to numeric records. This check does
not feed outcomes or choices into the new frozen screen.
"""
import argparse,csv,hashlib,importlib.util,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

def main(a):
    sys.path.insert(0,str(a.legacy_code))
    import config as C
    import prep
    items=[]
    for s in ('','2','3'):
        for r in pd.read_csv(a.metadata/f'star_table{s}.csv').to_dict('records'):items.append(dict(**r,suffix=s))
    allowed={r['target']for r in items};cols=['BJD',C.RV_COL,C.ERV_COL,'f_RV']+C.INDICATORS+C.OBS_COVARIATES;records=[]
    with zipfile.ZipFile(a.raw)as z,z.open('HARPS_RVBank_ver02.csv')as b:
        for r in csv.DictReader(io.TextIOWrapper(b,encoding='utf8')):
            if r['target']not in allowed:continue
            records.append(dict(target=r['target'],**{c:float(r[c])for c in cols}))
    frame=pd.DataFrame(records);results=[]
    for item in items:
        C.MIN_NIGHTS={'':80,'2':50,'3':35}[item['suffix']]
        d=prep.prepare_star(frame[frame.target==item['target']]);kept=d is not None
        r=dict(target=item['target'],historical_kept=bool(item['kept']),reproduced_kept=kept,kept_agrees=kept==bool(item['kept']))
        if kept:
            r.update(reproduced_nights=len(d['t']),historical_nights=int(item['nights'])if pd.notna(item.get('nights'))else None)
            r['nights_agree']=r['historical_nights']==len(d['t'])
            path=a.metadata/f"stars{item['suffix']}"/(item['target']+'.npz')
            if path.exists():
                old=np.load(path);checks={}
                for k in old.files:
                    x,y=old[k],d[k]
                    checks[k]={'same_shape':x.shape==y.shape,'array_equal':bool(np.array_equal(x,y,equal_nan=True))if x.dtype.kind not in'SU'else bool(np.array_equal(x,y))}
                    if x.shape==y.shape and x.dtype.kind in'fi':checks[k]['max_abs_diff']=float(np.max(abs(x-y)))
                r['supplied_npz_checks']=checks
        results.append(r)
    summary={'legacy_code_sha256':{n:hashlib.sha256((a.legacy_code/n).read_bytes()).hexdigest()for n in['config.py','prep.py','prep2.py','prep3.py']},'stars':len(results),'kept_agreements':sum(r['kept_agrees']for r in results),'historical_kept':sum(r['historical_kept']for r in results),'reproduced_kept':sum(r['reproduced_kept']for r in results),'nights_agreements':sum(r.get('nights_agree',False)for r in results),'supplied_npzs':sum('supplied_npz_checks'in r for r in results),'details':results}
    a.out.write_text(json.dumps(summary,indent=2,allow_nan=False));print(json.dumps({k:v for k,v in summary.items()if k!='details'},indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--raw',type=Path,required=True);p.add_argument('--metadata',type=Path,required=True);p.add_argument('--legacy-code',type=Path,required=True);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
