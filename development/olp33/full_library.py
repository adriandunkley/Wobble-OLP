"""Original 15 learner families/settings in the corrected nested detector.
Indicator features are transductive on observed covariates, never on velocities.
Not a port of the historical adaptive search or neural vetter.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from nested import Nested


def standardize(x):
    x = x - x.mean(0)
    sd = x.std(0)
    return x[:, sd > 1e-8] / sd[sd > 1e-8]


def smooth(t, z):
    dt = t[:, None] - t[None, :]
    var = np.var(z)
    if var < 1e-16:
        return np.zeros_like(z), np.zeros_like(z)
    eye = np.eye(len(t))
    def evaluate(p, ret=False):
        ell, a2, s2 = np.exp(p)
        K = a2 * np.exp(-.5 * (dt/ell)**2)
        cf = cho_factor(K + (s2+1e-8)*eye, lower=True)
        a = cho_solve(cf, z)
        if ret:
            return K@a, (-(dt/ell**2)*K)@a
        return .5*z@a + np.log(np.diag(cf[0])).sum()
    bounds = np.log([(3.,300.),(1e-4*var,10*var),(1e-3*var,10*var)])
    opts = [minimize(evaluate, np.log([ell,.5*var,.5*var]),
                     bounds=bounds, method='L-BFGS-B') for ell in (10.,40.,150.)]
    return evaluate(min(opts,key=lambda o:o.fun).x, True)


def library(t, Z, seed=20261206):
    raw = standardize(np.asarray(Z,float))
    if not raw.shape[1]:
        raise ValueError('at least one varying indicator required')
    m,d=zip(*(smooth(t,Z[:,j]) for j in range(Z.shape[1])))
    latent=standardize(np.column_stack([*m,*d]))
    if not latent.shape[1]:
        latent=np.zeros((len(t),1))
    both=np.column_stack([raw,latent]); rng=np.random.default_rng(seed)
    W=rng.normal(size=(both.shape[1],200))/np.sqrt(both.shape[1]); b=rng.uniform(-1,1,200)
    phi=standardize(np.tanh(both@W+b))
    out=[(x@x.T,a) for x in (raw,both) for a in (.1,1.,10.,100.)]
    for x in (raw,latent):
        dist=cdist(x,x,'sqeuclidean')/x.shape[1]
        out.extend((np.exp(-dist/(2*s*s)),1.) for s in (1.,2.,4.))
    out.append((phi@phi.T,10.))
    assert len(out)==15
    return out


class FullNested(Nested):
    def __init__(self,t,Z,A,err,seed=20261206):
        super().__init__(t,Z,A,err,seed=seed,kernels=library(t,Z,seed))
