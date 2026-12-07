"""Reconstruct only historical cohort names; never cut on radial-velocity values."""
import argparse, csv, hashlib, io, json, shutil, time, zipfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def number(v):
    try: return float(v)
    except (ValueError,TypeError): return np.nan

def read_metadata(source):
    items=[]
    for suffix in ('','2','3'):
        d=pd.read_csv(source/f'star_table{suffix}.csv')
        m=pd.read_csv(source/f'crossmatch_nea{suffix}.csv').set_index('target')
        for r in d.to_dict('records'):
            host=m.loc[r['target'],'host'] if r['target'] in m.index else np.nan
            items.append(dict(target=r['target'],pool='round'+(suffix or '1'),suffix=suffix,
                historical_kept=bool(r['kept']),historical_nights=None if pd.isna(r.get('nights')) else int(r['nights']),
                role='development' if r.get('dev',False) is True else 'previously_opened',
                host=None if pd.isna(host) else str(host)))
    assert len({x['target'] for x in items})==len(items)
    return sorted(items,key=lambda r:(r['role']!='development',r['target']))

def build(raw_zip,metadata,output):
    cfg=json.loads((HERE/'protocol.json').read_text());actual=sha(raw_zip)
    if actual!=cfg['raw_sha256']:raise ValueError('Raw archive digest does not match the frozen source')
    items=read_metadata(metadata); allowed={x['target'] for x in items}; zcols=cfg['covariates']
    columns=['BJD','RV_mlc_nzp','e_RV_mlc_nzp','f_RV']+zcols
    rows=defaultdict(list)
    with zipfile.ZipFile(raw_zip) as z, z.open('HARPS_RVBank_ver02.csv') as b:
        reader=csv.DictReader(io.TextIOWrapper(b,encoding='utf8'))
        for r in reader:
            # No outsider velocity is converted, retained, selected or analysed.
            if r['target'] in allowed:rows[r['target']].append([number(r[c]) for c in columns])
    (output/'full').mkdir(parents=True,exist_ok=True);(output/'scan').mkdir(exist_ok=True)
    reports=[]
    for item in items:
        name=item['target'];a=np.asarray(rows[name],float);r=dict(item,raw_rows=len(a),eligible=False)
        if not len(a):r['reason']='not_found_in_raw';reports.append(r);continue
        good=np.isfinite(a[:,:4]).all(1)&(a[:,2]>0)&(a[:,3]==0)
        b=a[good];r['valid_exposures']=len(b);r['rejected_exposures']=int((~good).sum())
        if not len(b):r['reason']='no_valid_exposures';reports.append(r);continue
        nightly=[]
        for night in np.unique(np.floor(b[:,0])):
            v=b[np.floor(b[:,0])==night];w=1/v[:,2]**2
            z=[]
            for k in range(4,b.shape[1]):
                m=np.isfinite(v[:,k]);z.append(np.average(v[m,k],weights=w[m]) if m.any() else np.nan)
            nightly.append([np.average(v[:,0],weights=w),np.average(v[:,1],weights=w),np.sqrt(1/w.sum()),*z])
        c=np.asarray(nightly);t,y,e=c[:,:3].T;era=(t>=cfg['era_boundary_bjd']).astype(int);Z=c[:,3:]
        r.update(full_nights=len(t),span_days=float(np.ptp(t)),n_pre_full=int((era==0).sum()),n_post_full=int((era==1).sum()))
        cov=[];stats=[];names=[]
        for j,namez in enumerate(zcols):
            mask=np.isfinite(Z[:,j]);coverage=float(mask.mean())
            if coverage<.70:continue
            median=float(np.median(Z[mask,j]));v=np.where(mask,Z[:,j],median);mean=float(v.mean());sd=float(v.std())
            if sd<=1e-12:continue
            cov.append((v-mean)/sd);names.append(namez);stats.append(dict(name=namez,coverage=coverage,median=median,mean=mean,sd=sd))
        zz=np.column_stack(cov) if cov else np.empty((len(t),0));names=np.asarray(names,dtype='U16');act=~np.isin(names,['BERV','SNR_DRS'])
        content=dict(t=t,rv=y,erv=e,era=era,Z=zz,znames=names,is_activity=act)
        full=output/'full'/f'{name}.npz';np.savez_compressed(full,**content)
        r['full_npz_sha256']=sha(full);r['n_covariates']=zz.shape[1];r['covariate_statistics']=stats
        reasons=[]
        if len(t)<cfg['minimum_valid_nights']:reasons.append('fewer_than_35_valid_nights')
        if np.ptp(t)<cfg['minimum_span_days']:reasons.append('span_below_30_days')
        if zz.shape[1]<cfg['minimum_covariates']:reasons.append('no_varying_covariates')
        if reasons:r['reason']=';'.join(reasons);reports.append(r);continue
        idx=np.unique(np.rint(np.linspace(0,len(t)-1,min(len(t),cfg['maximum_scan_nights']))).astype(int))
        scanned={k:(v[idx] if k not in ['znames','is_activity'] else v)for k,v in content.items()}
        scanned['full_row_indices']=idx
        path=output/'scan'/f'{name}.npz';np.savez_compressed(path,**scanned)
        r.update(eligible=True,reason='eligible',scan_nights=len(idx),thinned=len(idx)<len(t),
                 n_pre_scan=int((era[idx]==0).sum()),n_post_scan=int((era[idx]==1).sum()),scan_npz_sha256=sha(path))
        reports.append(r)
        if item['role']=='development':print('DEV_READY',name,len(t),len(idx),flush=True)
    report=dict(protocol_sha256=sha(HERE/'protocol.json'),prepare_script_sha256=sha(__file__),raw_sha256=actual,
        n_whitelisted=len(items),n_historically_kept=sum(x['historical_kept'] for x in items),
        n_eligible=sum(r['eligible'] for r in reports),stars=reports)
    (output/'preparation.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    pd.DataFrame([{k:v for k,v in r.items() if k!='covariate_statistics'}for r in reports]).to_csv(output/'preparation.csv',index=False)
    print(json.dumps({k:v for k,v in report.items() if k!='stars'},indent=2),flush=True)
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--raw',type=Path,required=True);p.add_argument('--metadata',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);build(a.raw,a.metadata,a.out)
