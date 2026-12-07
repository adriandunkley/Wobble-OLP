"""Development-only checks: known synthetic nulls and previously opened HARPS stars."""
import json, sys, hashlib, time
from pathlib import Path
import numpy as np
from nested import Nested,base,grid,scan,empirical_p


def case(seed=521):
    rng=np.random.default_rng(seed)
    t=np.sort(rng.uniform(0,1800,64)); e=rng.uniform(.6,1.4,len(t))
    phase=2*np.pi*t/28
    Z=np.column_stack([np.sin(phase)+rng.normal(0,.3,len(t)),np.cos(phase)+rng.normal(0,.3,len(t)),
                       np.sin(t/250)+rng.normal(0,.2,len(t)),rng.normal(size=len(t))])
    A=base(t,np.zeros(len(t))); f,D=grid(t); model=Nested(t,Z,A,e)
    dt=t[:,None]-t[None,:]
    K=1.4**2*np.exp(-np.abs(dt)/70-2*np.sin(np.pi*dt/28)**2)+np.diag(e**2+.3**2)
    L=np.linalg.cholesky(K)
    def noise(seed,stress=False):
        r=np.random.default_rng(seed)
        y=2*Z[:,0]+.8*(Z[:,1]**2-1)+.5*Z[:,2]+L@r.normal(size=len(t))
        if stress: y += 3*np.sin(2*np.pi*t/43+r.uniform(0,2*np.pi))
        return y
    def scores(y):
        S,_=model.smoother(y); return np.array([scan(y,A,D,1/e**2),scan(y,A,D,1/e**2,S)])
    cal=np.array([scores(noise(s)).max(1) for s in range(31000,31299)])
    # Single global maximum across detector choice and frequency; use same paired null draws.
    union=cal.max(1)
    stress_cal=np.array([scores(noise(s,True)).max(1) for s in range(31000,31299)])
    def robust_p(mx):
        return np.array([max(empirical_p(x,cal[:,j]),empirical_p(x,stress_cal[:,j])) for j,x in enumerate(mx)])
    def evaluate(stress=False):
        null=np.zeros(4,int); short=np.zeros(4,int); giant=np.zeros(4,int)
        for s in range(32000,32120):
            y=noise(s,stress); p=scores(y); mx=p.max(1)
            null += [empirical_p(mx[0],cal[:,0])<=.05, empirical_p(mx[1],cal[:,1])<=.05,empirical_p(mx.max(),union)<=.05,np.min(robust_p(mx))<=.025]
            for P,K,counts in [(17.,2.,short),(480.,6.,giant)]:
                # exact grid point avoids grid mismatch; refit smoother for injected outcome
                i=np.argmin(abs(f-1/P)); freq=f[i]
                ph=np.random.default_rng(s+10000).uniform(0,2*np.pi)
                p=scores(y+K*np.cos(2*np.pi*(t-t.min())*freq+ph)); k=p.argmax(1); mx=p.max(1)
                hit=np.abs(f[k]-freq)<=max(1.5/np.ptp(t),.02*freq)
                counts += [hit[0] and empirical_p(mx[0],cal[:,0])<=.05,
                           hit[1] and empirical_p(mx[1],cal[:,1])<=.05,
                           np.any(hit & np.array([empirical_p(x,union)<=.05 for x in mx])),
                           np.any(hit & (robust_p(mx)<=.025))]
        return {'n':120,'null_accept':null.tolist(),'short_recovered':short.tolist(),'giant_recovered':giant.tolist()}
    return {'methods':['GLS','nested_OLP','joint_GLS_OLP','robust_Bonferroni_joint'],'n_calibration_per_family':len(cal),'alpha':.05,
            'calibration_seed_range':[31000,31298],'evaluation_seed_range':[32000,32119],
            'matched':evaluate(),'misspecified_steady_rotation':evaluate(True)}


def dev(root):
    # Verify names against original development hash before opening any star.
    output=[]
    for name in ('GJ514','HD20003','GJ436'):
        assert int(hashlib.sha256(name.encode()).hexdigest(),16)%6==0
        with np.load(Path(root)/'data'/'stars'/(name+'.npz'),allow_pickle=False) as d:
            t,Z,y,e,era=(d[k] for k in ('t','Z','rv','erv','era'))
        A=base(t,era); model=Nested(t,Z,A,e); S,c=model.smoother(y)
        for i,(te,outer,inners,final) in enumerate(model.folds):
            changed=y.copy(); changed[~outer]+=123
            S2,c2=model.smoother(changed)
            np.testing.assert_allclose(c[i],c2[i],atol=1e-12)
            np.testing.assert_allclose((S@y)[te],(S2@changed)[te],atol=1e-10)
        f,D=grid(t); p0=scan(y,A,D,1/e**2); p1=scan(y,A,D,1/e**2,S)
        output.append({'star':name,'n_nights':len(t),'folds':len(model.folds),'nonzero_folds':int(np.count_nonzero(c.sum(1))),
                       'max_gls_period_days':float(1/f[p0.argmax()]),'max_nested_period_days':float(1/f[p1.argmax()]),'perturbation_pass':True})
    return output

if __name__=='__main__':
    result={'synthetic':case(),'development_only':dev(sys.argv[1]) if len(sys.argv)>1 else None}
    print(json.dumps(result,indent=2))
