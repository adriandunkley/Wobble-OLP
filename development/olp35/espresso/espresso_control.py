"""Run the fixed external-instrument positive-control protocol."""
from __future__ import annotations
import argparse,hashlib,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'olp34'))
from real_harps import FixedScan,fit_at,EDGES,METHODS
from full_library import FullNested
from nested import grid,scan,fit_wls

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def bin_nightly(frame,kind):
    rows=[]
    f=frame.copy();f['night']=np.floor(f.bjd).astype(int)
    for (night,seg),g in f.groupby(['night','instrument_segment'],sort=True):
        w=1/g[f'rv_{kind}_err_ms'].to_numpy()**2
        wa=1/g.fwhm_err_ms.to_numpy()**2
        rows.append({'bjd':float(np.average(g.bjd,weights=w)),
                     'rv_ms':float(np.average(g[f'rv_{kind}_ms'],weights=w)),
                     'err_ms':float(1/np.sqrt(w.sum())),
                     'fwhm_ms':float(np.average(g.fwhm_ms,weights=wa)),
                     'segment':seg,'exposures':len(g)})
    return pd.DataFrame(rows).sort_values('bjd').reset_index(drop=True)

def analyse(tab,kind):
    t=tab.bjd.to_numpy();t-=t.min();y=tab.rv_ms.to_numpy();y-=np.median(y)
    e=tab.err_ms.to_numpy();w=1/e**2;segments=tab.segment.to_numpy();seg=np.unique(segments)
    tc=(t-t.mean())/np.ptp(t)
    A=np.column_stack([np.ones(len(t)),tc,tc*tc]+[(segments==s).astype(float) for s in seg[1:]])
    z=tab.fwhm_ms.to_numpy().copy()
    for s in seg:z[segments==s]-=np.mean(z[segments==s])
    Z=((z-z.mean())/z.std())[:,None];X=np.column_stack([A,Z])
    model=FullNested(t,Z,A,e);f,D=grid(t,oversample=3);P=1/f
    bands=[np.flatnonzero((P>=a)&(P<b)) for a,b in zip(EDGES[:-1],EDGES[1:])]
    bands=[b for b in bands if len(b)]
    sources=np.array([0 if np.min(P[b])>=200 else 2 for b in bands])
    fs0,fs1=FixedScan(A,D,w),FixedScan(X,D,w)
    def evaluate(v,detail=False):
        S,c=model.smoother(v);powers=np.array([fs0(v),fs1(v),scan(v,A,D,w,S)])
        idx=np.array([[b[np.argmax(p[b])] for b in bands] for p in powers])
        maxima=np.take_along_axis(powers,idx,1)
        maxima=np.vstack([maxima,maxima[sources,np.arange(len(bands))]])
        idx=np.vstack([idx,idx[sources,np.arange(len(bands))]])
        return (maxima,idx,S,c,powers) if detail else maxima
    mu=X@fit_wls(X,y,w);r=y-mu
    sigma=max(1.4826*np.median(abs(r-np.median(r))),np.median(e),.1)
    extra=max(sigma*sigma-np.median(e*e),.2**2)
    good=(P>=5)&(P<=100);pa=fs0(Z[:,0]);rot=float(P[np.flatnonzero(good)[np.argmax(pa[good])]])
    dt=t[:,None]-t[None,:];ex=np.exp(-abs(dt)/max(2*rot,10));per=np.cos(2*np.pi*dt/rot)
    eye=np.diag(e*e);I=np.eye(len(t))
    cov=[eye+extra*I,eye+extra*(.3*I+.7*ex*np.exp(-2*np.sin(np.pi*dt/rot)**2)),
         eye+extra*(.3*I+.25*ex+.45*per)]
    L=[np.linalg.cholesky(c+1e-8*I) for c in cov];rng=np.random.default_rng(20261206)
    ref=np.array([[evaluate(mu+ll@rng.normal(size=len(t))) for _ in range(59)] for ll in L])
    med=np.median(ref,axis=1).max(axis=0)
    scale=np.maximum((np.quantile(ref,.9,axis=1)-np.median(ref,axis=1)).max(axis=0),.005)
    cal=np.array([[((evaluate(mu+ll@rng.normal(size=len(t)))-med)/scale).max(axis=1)
                   for _ in range(199)] for ll in L])
    maximum,idx,S,c,powers=evaluate(y,True);score=(maximum-med)/scale
    rows=[]
    for k,method in enumerate(METHODS):
        for j,b in enumerate(bands):
            i=idx[k,j];source=k if k<3 else sources[j];aa=X if source==1 else A;ss=S if source==2 else None
            step=f[1]-f[0];opt=minimize_scalar(lambda ff:fit_at(t,y,aa,w,ff,ss)[0],
               bounds=(max(f[0],f[i]-step),min(f[-1],f[i]+step)),method='bounded',options={'xatol':step*1e-5})
            ff=float(opt.x);_,ab=fit_at(t,y,aa,w,ff,ss)
            pp=float(np.max((1+(cal[:,:,k]>=score[k,j]).sum(axis=1))/200))
            rows.append({'reduction':kind,'method':method,'band':j,'period_days':1/ff,
                         'grid_period_days':float(P[i]),'amplitude_ms':float(np.linalg.norm(ab)),
                         'power':float(maximum[k,j]),'p_model':pp,'pass_05':pp<=.05,
                         'matches_proxima_b':bool(abs((1/ff)/11.184650-1)<=.02)})
    best=[{'method':METHODS[k],'period_days':float(P[p.argmax()]),'power':float(p.max())} for k,p in enumerate(powers)]
    return {'reduction':kind,'n_nights':len(t),'n_input_exposures':int(tab.exposures.sum()),
            'span_days':float(np.ptp(t)),'segment_nights':tab.segment.value_counts().to_dict(),
            'nuisance_rank':int(np.linalg.matrix_rank(A)),'n_active_folds':int(np.count_nonzero(c.sum(1))),
            'activity_proxy_period_days':rot,'strongest_peaks':best,'rows':rows,
            'periodogram':{'period_days':P.tolist(),**{METHODS[k]:p.tolist() for k,p in enumerate(powers)}}}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);data=pd.read_csv(a.input)
    assert len(data)==114 and data.bjd.nunique()==114
    assert np.isfinite(data.select_dtypes(include='number')).all().all()
    assert all((data[f'rv_{k}_err_ms']>0).all() for k in ['tm','ccf'])
    out={'input_sha256':sha(a.input),'protocol_sha256':sha(Path(__file__).with_name('protocol.json')),
         'code_sha256':sha(__file__),'n_ref':59,'n_cal':199,'runs':[]}
    t0=time.time()
    for kind in ['tm','ccf']:
        tab=bin_nightly(data,kind);tab.to_csv(a.out/f'proxima_{kind}_nightly.csv',index=False)
        run=analyse(tab,kind);out['runs'].append(run)
        print(kind,'nights',run['n_nights'],'matches',[r for r in run['rows'] if r['matches_proxima_b']],flush=True)
        out['runtime_seconds']=time.time()-t0;(a.out/'espresso_results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    pd.DataFrame([r for run in out['runs'] for r in run['rows']]).to_csv(a.out/'espresso_candidates.csv',index=False)
if __name__=='__main__':main()
