"""Retrospective HARPS screen. No new holdout, no new-planet confirmation."""
import argparse, hashlib, json, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from full_library import FullNested
from nested import base, grid, scan, fit_wls
EDGES=np.array([2.,5.,10.,20.,35.,60.,100.,200.,np.inf]); METHODS=('GLS','LIN','nested','split')
N_REF,N_CAL=20,59; ALPHA=.05; SALT='OLP34-retrospective-2026-12-06'; DEMO=('GJ551','GJ581','GJ674','GJ876','HD41248','GJ436')
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def stable(s):return int(hashlib.sha256((SALT+str(s)).encode()).hexdigest()[:16],16)
def sample(root):
    out=[]
    for pool,suffix in [('round1',''),('round2','2'),('round3','3')]:
        tab=pd.read_csv(root/f'star_table{suffix}.csv');match=pd.read_csv(root/f'crossmatch_nea{suffix}.csv')
        tab=tab[tab.kept==True].merge(match[['target','host']],on='target',how='left')
        if pool=='round1':tab=tab[(tab.dev==False)&(tab.nights<=160)]
        tab=tab[~tab.target.isin(DEMO)]
        for host in (True,False):
            sub=tab[tab.host.notna()==host].copy();sub['rank']=sub.target.map(stable)
            for r in sub.sort_values('rank').head(4).itertuples():out.append(dict(pool=pool,suffix=suffix,target=r.target,role='stratified',host=None if pd.isna(r.host) else r.host))
    match=pd.read_csv(root/'crossmatch_nea.csv').set_index('target')
    for name in DEMO:
        h=match.loc[name,'host'];out.append(dict(pool='round1_demo',suffix='',target=name,role='illustrative',host=None if pd.isna(h) else h))
    return out
class FixedScan:
    def __init__(self,A,D,w):
        n,m,_=D.shape;self.sw=np.sqrt(w);X=self.sw[:,None]*A
        U,s,_=np.linalg.svd(X,full_matrices=False);self.Q=U[:,s>1e-9*s[0]]
        B=self.sw[:,None]*D.reshape(n,-1);B-=self.Q@(self.Q.T@B);B=B.reshape(n,m,2)
        self.a,self.b=B[:,:,0].copy(),B[:,:,1].copy();a,b=self.a,self.b
        self.aa,self.bb,self.ab=(a*a).sum(0),(b*b).sum(0),(a*b).sum(0)
        det=self.aa*self.bb-self.ab*self.ab;self.safe=np.where(det>1e-12*self.aa*self.bb,det,np.inf)
    def __call__(self,y):
        r=self.sw*y;r-=self.Q@(self.Q.T@r);ay,by=self.a.T@r,self.b.T@r
        return np.clip((self.bb*ay**2+self.aa*by**2-2*self.ab*ay*by)/self.safe/max(r@r,1e-20),0,1)
def fit_at(t,y,A,w,f,S=None):
    d=np.column_stack([np.cos(2*np.pi*t*f),np.sin(2*np.pi*t*f)]);X=np.column_stack([A,d]);T=np.eye(len(t)) if S is None else np.eye(len(t))-S
    b=fit_wls(T@X,T@y,w);r=T@(y-X@b);return float(np.sum(w*r*r)),b[-2:]
def coherence(t,y,A,Z,w,f):
    d=np.column_stack([np.cos(2*np.pi*t*f),np.sin(2*np.pi*t*f)]);bs=[];ks=[]
    for ii in np.array_split(np.argsort(t),2):
        if len(ii)<max(Z.shape[1]+6,15) or np.ptp(t[ii])*f<2:return None,None
        x=np.column_stack([A[ii],Z[ii],d[ii]]);U,s,_=np.linalg.svd(x[:,:-2],full_matrices=False);q=U[:,s>1e-9*s[0]]
        if np.linalg.matrix_rank(d[ii]-q@(q.T@d[ii]))<2:return None,None
        b=fit_wls(x,y[ii],w[ii])[-2:];bs.append(b);ks.append(float(np.linalg.norm(b)))
    if min(ks)<1e-10:return None,None
    return float(np.degrees(np.arccos(np.clip(np.dot(bs[0],bs[1])/(ks[0]*ks[1]),-1,1)))),min(ks)/max(ks)
def compute(root,item):
    t0=time.time();target=item['target'];path=root/f"stars{item['suffix']}"/(target+'.npz')
    with np.load(path,allow_pickle=False) as d:
        t,Z,y,e,era=(d[k] for k in ('t','Z','rv','erv','era'));names=d['znames'].tolist();act=d['is_activity'].astype(bool)
    t=t-t.min();w=1/e**2;A=base(t,era);X=np.column_stack([A,Z]);m=FullNested(t,Z,A,e)
    f,D=grid(t,oversample=3);period=1/f
    bands=[np.flatnonzero((period>=lo)&(period<hi)) for lo,hi in zip(EDGES[:-1],EDGES[1:])];bands=[b for b in bands if len(b)]
    fs0,fs1=FixedScan(A,D,w),FixedScan(X,D,w);sources=np.array([0 if np.min(period[b])>=200 else 2 for b in bands])
    def evaluate(v,ret=False):
        S,c=m.smoother(v);p=np.array([fs0(v),fs1(v),scan(v,A,D,w,S)])
        idx=np.array([[b[np.argmax(row[b])] for b in bands] for row in p]);power=np.take_along_axis(p,idx,1)
        power=np.vstack([power,power[sources,np.arange(len(bands))]]);idx=np.vstack([idx,idx[sources,np.arange(len(bands))]])
        return (power,idx,S,c) if ret else power
    # Plug-in null parameters estimated from observed series. These are model-based scores, not validated FAPs.
    mu=X@fit_wls(X,y,w);r=y-mu;sigma=max(1.4826*np.median(abs(r-np.median(r))),np.median(e),.1);extra=max(sigma*sigma-np.median(e**2),.2**2)
    good=(period>=5)&(period<=100);p_ind=[(j,fs0(Z[:,j])) for j in np.flatnonzero(act)]
    if p_ind and good.any():
        best=max(p_ind,key=lambda a:float(a[1][good].max()));rot=float(period[np.flatnonzero(good)[np.argmax(best[1][good])]])
    else:rot=28.
    dt=t[:,None]-t[None,:];eye=np.diag(e**2);ex=np.exp(-abs(dt)/max(rot*2,10));per=np.cos(2*np.pi*dt/rot)
    cov=[eye+extra*np.eye(len(t)),eye+extra*(.30*np.eye(len(t))+.70*ex*np.exp(-2*np.sin(np.pi*dt/rot)**2)),eye+extra*(.30*np.eye(len(t))+.25*ex+.45*per)]
    L=[np.linalg.cholesky(C+1e-8*np.eye(len(t))) for C in cov];rng=np.random.default_rng(stable(target))
    ref=np.array([[evaluate(mu+ll@rng.normal(size=len(y))) for _ in range(N_REF)] for ll in L]);med=np.median(ref,axis=1).max(axis=0);sc=np.maximum((np.quantile(ref,.9,axis=1)-np.median(ref,axis=1)).max(axis=0),.005)
    cal=np.array([[((evaluate(mu+ll@rng.normal(size=len(y)))-med)/sc).max(axis=1) for _ in range(N_CAL)] for ll in L]);power,idx,S,c=evaluate(y,True);score=(power-med)/sc
    rows=[]
    for k,method in enumerate(METHODS):
        for j,b in enumerate(bands):
            i=idx[k,j];freq=f[i];source=k if k<3 else sources[j];aa=X if source==1 else A;ss=S if source==2 else None
            step=f[1]-f[0];lo=max(f[0],freq-step);hi=min(f[-1],freq+step)
            opt=minimize_scalar(lambda ff:fit_at(t,y,aa,w,ff,ss)[0],bounds=(lo,hi),method='bounded',options={'xatol':step*1e-5});ff=float(opt.x)
            _,ab=fit_at(t,y,aa,w,ff,ss);p=float(np.max((1+(cal[:,:,k]>=score[k,j]).sum(axis=1))/(N_CAL+1)))
            indrel=max((float(v[i]/max(v.max(),1e-12)) for _,v in p_ind),default=0.);phase,ratio=coherence(t,y,A,Z,w,ff)
            rows.append(dict(target=target,pool=item['pool'],role=item['role'],method=method,source=METHODS[source],band=j,period_days=1/ff,grid_period_days=float(period[i]),amplitude_ms=float(np.linalg.norm(ab)),power=float(power[k,j]),score=float(score[k,j]),p_model=p,pass_05=p<=ALPHA,indicator_relative_power=indrel,phase_difference_deg=phase,half_amplitude_ratio=ratio,rot_proxy_days=rot))
    return dict(**item,n=len(t),span=float(np.ptp(t)),n_ind=len(names),n_active_folds=int(np.count_nonzero(c.sum(1))),sigma=float(sigma),npz_sha256=digest(path),runtime_seconds=time.time()-t0,rows=rows)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('data_root',type=Path);ap.add_argument('--out',type=Path,default=Path('real_results.json'));ap.add_argument('--workers',type=int,default=4);args=ap.parse_args();root=args.data_root
    selection=sample(root);args.out.with_name('selection.json').write_text(json.dumps({'salt':SALT,'selection':selection},indent=2));print('selection',len(selection),flush=True)
    completed=[];failures=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(compute,root,s):s for s in selection}
        for fut in as_completed(futures):
            item=futures[fut]
            try:
                result=fut.result();completed.append(result);print('OK',item['target'],result['n'],round(result['runtime_seconds'],1),flush=True)
            except Exception as ex:
                failures.append(dict(**item,error=repr(ex)));print('FAIL',item['target'],repr(ex),flush=True)
            args.out.write_text(json.dumps({'protocol':'retrospective; previously used HARPS cohorts only','n_ref':N_REF,'n_cal':N_CAL,'alpha':ALPHA,'selection':selection,'completed':sorted(completed,key=lambda x:(x['role'],x['pool'],x['target'])),'failures':failures},indent=2,allow_nan=False))
if __name__=='__main__':main()
