import numpy as np
from nested import Nested,base,grid,scan,purge,empirical_p


def fixture():
    rng=np.random.default_rng(817)
    t=np.sort(rng.uniform(0,1200,72))
    Z=rng.normal(size=(len(t),4)); Z[:,0]+=np.sin(t/30)
    y=Z[:,0]+rng.normal(size=len(t)); e=rng.uniform(.6,1.3,len(t))
    return t,Z,y,e


def test_outer_invariance():
    t,Z,y,e=fixture(); model=Nested(t,Z,base(t,np.zeros(len(t))),e)
    S,c=model.smoother(y)
    for i,(te,outer,inners,final) in enumerate(model.folds):
        assert final is not None
        assert np.all(S[np.ix_(te,~outer)]==0)
        changed=y.copy(); changed[~outer]+=np.linspace(10,100,(~outer).sum())
        S2,c2=model.smoother(changed)
        np.testing.assert_allclose(c[i],c2[i],atol=1e-12)
        np.testing.assert_allclose((S@y)[te],(S2@changed)[te],atol=1e-12)
        for val,tr,_ in inners:
            assert not np.any(tr & ~outer)
            assert not np.any(tr & purge(t,model.ch,val))


def test_fixed_smoother_amplitude():
    t,Z,y,e=fixture(); A=base(t,np.zeros(len(t))); mod=Nested(t,Z,A,e)
    S,_=mod.smoother(y); T=np.eye(len(t))-S
    D=np.column_stack([np.cos(t/20),np.sin(t/20)]); X=np.column_stack([A,D]); sw=1/e
    fit=lambda v: np.linalg.lstsq(sw[:,None]*(T@X),sw*(T@v),rcond=None)[0]
    b=np.array([2.,-1.3]); np.testing.assert_allclose((fit(y+D@b)-fit(y))[-2:],b,atol=1e-11)


def test_gls_and_pvalue():
    t,Z,y,e=fixture(); A=base(t,np.zeros(len(t))); f,D=grid(t)
    p=scan(y,A,D,1/e**2); assert np.all(np.isfinite(p)) and np.all((p>=0)&(p<=1))
    np.testing.assert_allclose(p,scan(y,A,D,1/e**2,np.zeros((len(t),len(t)))))
    assert empirical_p(10,[1,2,3])==.25
    assert empirical_p(2,[1,2,3])==.75


def test_full_library():
    from full_library import FullNested
    t,Z,y,e=fixture(); A=base(t,np.zeros(len(t))); model=FullNested(t,Z,A,e)
    assert len(model.K)==15
    S,c=model.smoother(y)
    assert np.count_nonzero(c.sum(1))>0
    for i,(te,outer,inners,final) in enumerate(model.folds):
        changed=y.copy(); changed[~outer]+=99
        S2,c2=model.smoother(changed)
        np.testing.assert_allclose(c[i],c2[i],atol=1e-12)
        np.testing.assert_allclose((S@y)[te],(S2@changed)[te],atol=1e-12)
    T=np.eye(len(t))-S
    D=np.column_stack([np.cos(t/20),np.sin(t/20)]); X=np.column_stack([A,D]); sw=1/e
    fit=lambda v: np.linalg.lstsq(sw[:,None]*(T@X),sw*(T@v),rcond=None)[0]
    b=np.array([2.,-1.3]); np.testing.assert_allclose((fit(y+D@b)-fit(y))[-2:],b,atol=1e-11)
