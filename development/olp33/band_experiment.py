"""Development experiment; no new real stars read. One detection per series.
Independent reference, calibration and evaluation draws for each design.
"""
import json
import numpy as np
from nested import base,grid,scan
from full_library import FullNested

EDGES=np.array([2,5,10,20,35,60,100,200,np.inf])
ALPHA=.05
N_REF,N_CAL,N_EVAL=80,199,80
METHODS=['GLS','LIN','FullNested','joint_bands','split_bands']
FAMILIES=['matched','steady43','variable_rotation','unseen_chirp']


def kepler(t,P,K,phase,e=0.):
    M=2*np.pi*(t-t.min())/P+phase; E=M.copy()
    for _ in range(15): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    return K*(np.cos(nu+.7)+e*np.cos(.7))


def design(seed,n,T):
    rng=np.random.default_rng(seed)
    t=np.sort(rng.uniform(0,T,n)); e=rng.uniform(.6,1.4,n)
    phase=2*np.pi*t/28
    Z=np.column_stack([np.sin(phase)+rng.normal(0,.3,n),np.cos(phase)+rng.normal(0,.3,n),
                       np.sin(t/250)+rng.normal(0,.2,n),rng.normal(size=n)])
    A=base(t,np.zeros(n)); f,D=grid(t); mod=FullNested(t,Z,A,e)
    dt=t[:,None]-t[None,:]
    K=1.4**2*np.exp(-abs(dt)/70-2*np.sin(np.pi*dt/28)**2)+np.diag(e**2+.3**2)
    L=np.linalg.cholesky(K)
    bands=[(1/f>=a)&(1/f<b) for a,b in zip(EDGES[:-1],EDGES[1:])]
    assert all(b.any() for b in bands)
    def null(seed,family):
        r=np.random.default_rng(seed)
        y=2*Z[:,0]+.8*(Z[:,1]**2-1)+.5*Z[:,2]+L@r.normal(size=n)
        phi=r.uniform(0,2*np.pi)
        if family==1: y+=3*np.sin(2*np.pi*t/43+phi)
        if family==2:
            p=r.uniform(25,65); k=r.uniform(1.5,4)
            y+=k*np.sin(2*np.pi*t/p+phi)
        if family==3:
            p=r.uniform(18,85); k=r.uniform(1.5,4)
            y+=k*np.sin(2*np.pi*(t/p+.2*t*t/(p*T))+phi)
        return y
    def peaks(y):
        S,_=mod.smoother(y)
        power=np.array([scan(y,A,D,1/e**2),scan(y,np.column_stack([A,Z]),D,1/e**2),scan(y,A,D,1/e**2,S)])
        idx=np.array([[np.flatnonzero(b)[np.argmax(row[b])] for b in bands] for row in power])
        return np.take_along_axis(power,idx,axis=1),f[idx]
    ref=np.array([[peaks(null(100000+s,h))[0] for s in range(N_REF)] for h in range(3)])
    loc=np.median(ref,axis=1).max(axis=0)
    scale=np.maximum((np.quantile(ref,.9,axis=1)-np.median(ref,axis=1)).max(axis=0),.005)
    split_mask=np.zeros((3,len(bands)),bool);split_mask[2,:-1]=True;split_mask[0,-1]=True
    def reduce(p,fr):
        s=(p-loc)/scale
        z=np.where(split_mask,s,-np.inf)
        idx=p.argmax(1); ix=np.unravel_index(s.argmax(),s.shape); jx=np.unravel_index(z.argmax(),z.shape)
        return np.r_[p[np.arange(3),idx],s[ix],z[jx]],np.r_[fr[np.arange(3),idx],fr[ix],fr[jx]]
    # Fresh calibration draws calibrate the entire selection across bands and methods.
    cal=np.array([[reduce(*peaks(null(200000+s,h)))[0] for s in range(N_CAL)] for h in range(3)])
    def accept(score):
        p=(1+(cal>=score[None,None,:]).sum(axis=1))/(N_CAL+1)
        return p.max(axis=0)<=ALPHA
    cases=[]
    for h,family in enumerate(FAMILIES):
        counts=np.zeros((4,len(METHODS)),int)
        for s in range(N_EVAL):
            y=null(300000+s,h); score,fr=reduce(*peaks(y));counts[0]+=accept(score)
            for i,(P,K,ecc) in enumerate([(17.3,2.,0.),(41.7,2.5,0.),(.35*np.ptp(t),6.,.4)],1):
                phi=np.random.default_rng(400000+s).uniform(0,2*np.pi)
                score,fr=reduce(*peaks(y+kepler(t,P,K,phi,ecc)))
                counts[i]+=accept(score)&(abs(fr-1/P)<=max(1.5/np.ptp(t),.02/P))
        cases.append(dict(family=family,counts=counts.tolist()))
    y=null(500000,1); S,c=mod.smoother(y); checks=[]
    for i,(te,outer,inners,final) in enumerate(mod.folds):
        changed=y.copy();changed[~outer]+=np.linspace(100,500,(~outer).sum())
        S2,c2=mod.smoother(changed)
        assert np.all(S[np.ix_(te,~outer)]==0)
        assert all(not np.any(tr&~outer) for _,tr,_ in inners)
        checks.append(max(float(np.max(abs(c[i]-c2[i]))),float(np.max(abs((S@y)[te]-(S2@changed)[te])))))
    assert max(checks)<1e-10
    return dict(seed=seed,n=n,span=float(np.ptp(t)),cases=cases,fold_errors=checks,active_folds=int(np.count_nonzero(c.sum(1))))


def main():
    out=dict(methods=METHODS,rows=['null','short_17.3d','near_rotation_41.7d','giant_e0.4'],
             reference=N_REF,calibration=N_CAL,evaluation=N_EVAL,alpha=ALPHA,designs=[])
    for params in [(521,48,1800),(722,64,1200),(923,96,900)]:
        out['designs'].append(design(*params))
        print('completed',params,flush=True)
        with open('band_results.json','w') as f:json.dump(out,f,indent=2)
    return out

if __name__=='__main__':main()
