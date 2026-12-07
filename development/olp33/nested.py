"""Experimental OLP-3.2 detector core; not the retrained OLP-3 neural vetter."""
import numpy as np
from scipy.optimize import nnls
from scipy.spatial.distance import cdist


def chunks(t):
    order = np.argsort(t)
    out = np.zeros(len(t), int)
    c, start = 0, t[order[0]]
    for k, i in enumerate(order):
        if k and (t[i]-t[order[k-1]] > 20 or t[i]-start > 60):
            c += 1
            start = t[i]
        out[i] = c
    return out


def purge(t, ch, test, buffer=10.):
    excluded = np.zeros(len(t), bool)
    for c in np.unique(ch[test]):
        tc = t[ch == c]
        excluded |= (t >= tc.min()-buffer) & (t <= tc.max()+buffer)
    return excluded


def base(t, era):
    x = (t-t.mean())/np.ptp(t)
    return np.column_stack([np.ones(len(t)), x, x*x] +
                           ([era] if np.ptp(era) else []))


def fit_wls(A, y, w):
    sw = np.sqrt(w)
    return np.linalg.lstsq(sw[:, None]*A, sw*y, rcond=None)[0]


class Nested:
    """Outer-group purged, inner-group purged stacking. Fixed design and formal weights.

    Only indicator covariates (not RV) are used in kernel/feature construction.
    An entire outer group and its buffer are excluded at *both* levels.
    A separate final global fit is not an out-of-fold prediction.
    """
    def __init__(self, t, Z, A, err, seed=20261206, kernels=None):
        t, Z, A, err = map(np.asarray, (t, Z, A, err))
        if not (len(t) == len(Z) == len(A) == len(err)) or np.any(err <= 0):
            raise ValueError('invalid inputs')
        if not all(np.isfinite(x).all() for x in (t,Z,A,err)):
            raise ValueError('nonfinite inputs')
        self.t, self.A, self.w = t, A, 1/err**2
        self.ch = ch = chunks(t)
        ids = np.random.default_rng(seed).permutation(np.unique(ch))
        self.groups = groups = np.array([dict(zip(ids,np.arange(len(ids))%5))[c] for c in ch])
        z = (Z-Z.mean(0))/np.maximum(Z.std(0),1e-8)
        # Reduced, explicit covariate-only library: 3 ridge and 3 RBF maps.
        if kernels is None:
            kernels = [(z@z.T, a) for a in (0.1,1.,10.)]
            d2 = cdist(z,z,'sqeuclidean')/max(z.shape[1],1)
            kernels += [(np.exp(-d2/(2*a*a)),1.) for a in (0.5,1.,2.)]
        self.K = kernels
        self.folds = []
        def maps(te,tr):
            return [np.linalg.solve(K[np.ix_(tr,tr)]+lam*np.eye(tr.sum()),
                                    K[np.ix_(tr,te)]).T for K,lam in kernels]
        for g in np.unique(groups):
            te = groups == g
            outer = ~purge(t,ch,te)
            inners = []
            for h in np.unique(groups[outer]):
                val = outer & (groups == h)
                tr = outer & ~purge(t,ch,val)
                if tr.sum() < A.shape[1]+3 or np.linalg.matrix_rank(A[tr]) < A.shape[1]:
                    continue
                inners.append((val,tr,maps(val,tr)))
            final = maps(te,outer) if outer.sum() >= A.shape[1]+3 and inners else None
            self.folds.append((te,outer,inners,final))

    def smoother(self,y):
        y = np.asarray(y,float)
        S = np.zeros((len(y),len(y)))
        coefs = []
        for te,outer,inners,final in self.folds:
            coef = np.zeros(len(self.K))
            if final is not None:
                P, target, weights = [],[],[]
                for val,tr,M in inners:
                    beta = fit_wls(self.A[tr],y[tr],self.w[tr])
                    r = y[tr]-self.A[tr]@beta
                    P.append(np.column_stack([m@r for m in M]))
                    target.append(y[val]-self.A[val]@beta)
                    weights.append(np.sqrt(self.w[val]))
                p, r, sw = np.vstack(P),np.concatenate(target),np.concatenate(weights)
                # tiny ridge stabilises NNLS; sum <= 1 via normalisation
                coef = nnls(np.vstack([sw[:,None]*p,1e-6*np.eye(len(coef))]),
                            np.r_[sw*r,np.zeros(len(coef))])[0]
                coef /= max(1.,coef.sum())
                S[np.ix_(te,outer)] = sum(c*m for c,m in zip(coef,final))
            coefs.append(coef)
        return S,np.asarray(coefs)


def scan(y,A,D,w,S=None):
    """D: N x M x 2 sine/cosine design. Refit S on each altered outcome before calling."""
    n,m,_ = D.shape
    T = np.eye(n) if S is None else np.eye(n)-S
    sw = np.sqrt(w)
    X = sw[:,None]*(T@A)
    U,s,_ = np.linalg.svd(X,full_matrices=False)
    Q = U[:,s>1e-9*s[0]]
    r = sw*(T@y); r -= Q@(Q.T@r)
    B = sw[:,None]*(T@D.reshape(n,-1)); B -= Q@(Q.T@B)
    B = B.reshape(n,m,2)
    a,b = B[:,:,0],B[:,:,1]
    aa,bb,ab = (a*a).sum(0),(b*b).sum(0),(a*b).sum(0)
    ay,by = a.T@r,b.T@r
    det = aa*bb-ab*ab
    safe = np.where(det>1e-12*aa*bb,det,np.inf)
    gain = (bb*ay**2+aa*by**2-2*ab*ay*by)/safe
    return np.clip(gain/max(r@r,1e-20),0,1)


def grid(t,period_min=2.,oversample=5):
    f = np.arange(1/np.ptp(t),1/period_min,1/(oversample*np.ptp(t)))
    ang = 2*np.pi*np.outer(t-t.min(),f)
    return f,np.stack([np.cos(ang),np.sin(ang)],axis=-1)


def empirical_p(score, calibration):
    """Rank-based Monte Carlo p-value; valid under exchangeable null scores only."""
    calibration=np.asarray(calibration)
    return (1+np.count_nonzero(calibration>=score))/(len(calibration)+1)
