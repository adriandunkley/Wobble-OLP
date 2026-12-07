"""Regression on three previously used development stars; never open new pools."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from full_library import FullNested
from nested import base


def check(root):
    out=[]
    for name in ('GJ514','HD20003','GJ436'):
        assert int(hashlib.sha256(name.encode()).hexdigest(),16)%6==0
        with np.load(Path(root)/'data'/'stars'/(name+'.npz'),allow_pickle=False) as d:
            t,Z,y,e,era=(d[k] for k in ('t','Z','rv','erv','era'))
        m=FullNested(t,Z,base(t,era),e); S,c=m.smoother(y); err=[]
        for i,(te,outer,inners,final) in enumerate(m.folds):
            yy=y.copy(); yy[~outer]+=np.linspace(100,500,(~outer).sum())
            S2,c2=m.smoother(yy)
            assert np.all(S[np.ix_(te,~outer)]==0)
            err.append(max(float(np.max(abs(c[i]-c2[i]))),float(np.max(abs((S@y)[te]-(S2@yy)[te])))))
        assert max(err)<1e-10
        out.append(dict(star=name,n=len(t),learners=len(m.K),active_folds=int(np.count_nonzero(c.sum(1))),fold_errors=err))
    return out

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive_root');args=p.parse_args()
    print(json.dumps(check(args.archive_root),indent=2))
