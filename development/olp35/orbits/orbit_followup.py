"""Conditional, post-selection Keplerian fits; this is not a discovery test.

The linear velocity coefficients are profiled jointly with nuisance terms.
Jitter is fitted in every model, including the null. A single deterministic
configuration is used for each input; no candidate is promoted by this script.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution, minimize, minimize_scalar

SEED = 20261206
P0 = 27.131893


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    with np.load(path, allow_pickle=False) as d:
        out = {k: d[k].copy() for k in ("t", "rv", "erv", "era", "Z", "znames")}
    assert all(np.isfinite(out[k]).all() for k in ("t", "rv", "erv", "era", "Z"))
    assert np.all(out["erv"] > 0)
    return out


def nuisance(t, era, z, indicators=True):
    x = (t - np.mean(t)) / np.ptp(t)
    eras = np.unique(era)
    columns = [np.ones(len(t)), x, x*x]
    columns += [(era == g).astype(float) for g in eras[1:]]
    names = ["intercept", "scaled_time", "scaled_time_squared"]
    names += [f"era_{g}" for g in eras[1:]]
    if indicators:
        for j in range(z.shape[1]):
            s = np.std(z[:, j])
            if s > 1e-12:
                columns.append((z[:, j]-np.mean(z[:, j]))/s)
                names.append(f"indicator_{j}")
    return np.column_stack(columns), names


def true_anomaly(t, period, eccentricity, mean_anomaly):
    m = (2*np.pi*t/period + mean_anomaly + np.pi) % (2*np.pi) - np.pi
    ean = m + eccentricity*np.sin(m)
    for _ in range(60):
        delta = (ean-eccentricity*np.sin(ean)-m)/(1-eccentricity*np.cos(ean))
        ean -= delta
        if np.max(np.abs(delta)) < 2e-13:
            break
    residual = np.max(np.abs(ean-eccentricity*np.sin(ean)-m))
    if residual > 1e-10:
        raise ArithmeticError(f"Kepler equation failed: {residual}")
    den = 1-eccentricity*np.cos(ean)
    return (np.cos(ean)-eccentricity)/den, np.sqrt(1-eccentricity**2)*np.sin(ean)/den


def profile(y, err, x, jitter):
    variance = err**2 + jitter**2
    sw = 1/np.sqrt(variance)
    coef, _, rank, _ = np.linalg.lstsq(sw[:, None]*x, sw*y, rcond=None)
    residual = y-x@coef
    nll = .5*np.sum(residual**2/variance + np.log(2*np.pi*variance))
    return float(nll), coef, residual, int(rank)


def fit_fixed(y, err, x):
    cap = max(10., 5*np.std(y))
    opt = minimize_scalar(lambda j: profile(y, err, x, j)[0], bounds=(0., cap),
                          method="bounded", options={"xatol":1e-8})
    j = float(opt.x) if opt.fun < profile(y, err, x, 0.)[0] else 0.
    nll, b, r, rank = profile(y, err, x, j)
    return {"nll":nll, "coef":b, "residual":r, "rank":rank,
            "jitter_ms":j, "success":bool(opt.success)}


def circular(t, p):
    return np.column_stack([np.cos(2*np.pi*t/p), np.sin(2*np.pi*t/p)])


def fit_circular(t, y, err, x, bounds=None, period=P0):
    if bounds is None:
        out = fit_fixed(y, err, np.column_stack([x, circular(t, period)]))
        out.update(period_days=period, eccentricity=0., nonlinear_parameters=0)
        return out
    f = np.linspace(1/bounds[1], 1/bounds[0],
                    max(101, int(np.ptp(t)*12*(1/bounds[0]-1/bounds[1]))+1))
    nll = np.array([fit_fixed(y, err, np.column_stack([x,circular(t,1/v)]))["nll"] for v in f])
    # Refine multiple separated local minima to avoid one bounded minimisation
    # jumping over narrow alias peaks on a many-year baseline.
    peaks = [i for i in range(1,len(f)-1) if nll[i] <= nll[i-1] and nll[i] <= nll[i+1]]
    peaks = sorted(peaks, key=lambda i:nll[i])[:12] + [int(np.argmin(nll))]
    candidates = []
    for i in set(peaks):
        lo, hi = f[max(0,i-1)], f[min(len(f)-1,i+1)]
        opt = minimize_scalar(lambda v: fit_fixed(y,err,np.column_stack([x,circular(t,1/v)]))["nll"],
                              bounds=(lo,hi),method="bounded",options={"xatol":1e-13})
        candidates.append((float(opt.fun),float(opt.x)))
    _, ff = min(candidates)
    out = fit_fixed(y,err,np.column_stack([x,circular(t,1/ff)]))
    out.update(period_days=1/ff,eccentricity=0.,nonlinear_parameters=1,
               frequency_grid_size=len(f),bounds_days=list(bounds))
    return out


def fit_eccentric(t, y, err, x, circ, bounds, emax, seed):
    jcap = max(10.,5*np.std(y))
    def unpack(q):
        f,e,m0,j = q
        cv, sv = true_anomaly(t,1/f,e,m0)
        return profile(y,err,np.column_stack([x,cv+e,sv]),j)
    def objective(q):
        return unpack(q)[0]
    domain = [(1/bounds[1],1/bounds[0]),(0.,emax),(-np.pi,np.pi),(0.,jcap)]
    # Use two independent deterministic global starts and preserve both minima.
    trials = []
    for k in range(2):
        opt = differential_evolution(objective,domain,seed=seed+k,popsize=15,
                                     maxiter=350,tol=1e-8,polish=False,workers=1)
        polished = minimize(objective,opt.x,method="Nelder-Mead",bounds=domain,
                            options={"maxiter":2000,"xatol":1e-10,"fatol":1e-9})
        trials.append(polished if polished.fun < opt.fun else opt)
    q0 = np.array([1/circ["period_days"],0.,0.,circ["jitter_ms"]])
    for m0 in np.linspace(-np.pi,np.pi,8,endpoint=False):
        q=q0.copy();q[1]=min(.1,emax);q[2]=m0
        trials.append(minimize(objective,q,method="Nelder-Mead",bounds=domain,
                               options={"maxiter":1200,"xatol":1e-9,"fatol":1e-8}))
    best=min(trials,key=lambda a:a.fun)
    q=best.x if best.fun<objective(q0) else q0
    nll,b,r,rank=unpack(q)
    return dict(nll=nll,coef=b,residual=r,rank=rank,jitter_ms=float(q[3]),
                success=bool(best.success),period_days=float(1/q[0]),
                eccentricity=float(q[1]),mean_anomaly_reference_rad=float(q[2]),
                omega_rad=float(np.arctan2(-b[-1],b[-2])),nonlinear_parameters=3,
                eccentricity_cap=emax,bounds_days=list(bounds),
                optimiser_minima_nll=[float(v.fun) for v in trials],
                eccentricity_at_upper_boundary=bool(q[1] >= emax-1e-3))


def summarise(fit, n, name, null_nll, null_bic, orbit=True):
    k=fit["rank"]+1+fit.get("nonlinear_parameters",0)
    out={a:b for a,b in fit.items() if a not in ("coef","residual")}
    out.update(model=name,n_observations=n,n_parameters=k,
               bic=2*fit["nll"]+k*np.log(n),
               delta_bic_vs_null=2*fit["nll"]+k*np.log(n)-null_bic,
               twice_loglik_gain=2*(null_nll-fit["nll"]),
               residual_rms_ms=float(np.sqrt(np.mean(fit["residual"]**2))),
               linear_coefficients=fit["coef"].tolist())
    if orbit:
        out["semiamplitude_ms"]=float(np.linalg.norm(fit["coef"][-2:]))
        out["circular_phase_rad"]=float(np.arctan2(-fit["coef"][-1],fit["coef"][-2])) if fit["eccentricity"]==0 else None
        # Approximate dynamical quantities. Use the published reference stellar
        # mass, but do not interpret catalogue model ranges as Gaussian errors.
        G=6.67430e-11; MSUN=1.98847e30; MEARTH=5.9722e24; AU=149597870700.
        psec=fit["period_days"]*86400; amp=out["semiamplitude_ms"]
        mcoef=amp*np.sqrt(1-fit["eccentricity"]**2)*(psec/(2*np.pi*G))**(1/3)*MSUN**(2/3)/MEARTH
        acoef=(G*MSUN*psec*psec/(4*np.pi*np.pi))**(1/3)/AU
        out["conditional_msin_i_earth_per_solar_mass_power_2over3"]=float(mcoef)
        out["conditional_semimajor_axis_au_per_solar_mass_power_1over3"]=float(acoef)
        out["conditional_reference_mass_solar"]=.57
        out["conditional_msin_i_earth_at_reference_mass"]=float(mcoef*.57**(2/3))
        out["conditional_semimajor_axis_au_at_reference_mass"]=float(acoef*.57**(1/3))
    return out


def fit_case(data, label, indicators=True, bootstrap=False, eccentric=True):
    t=data["t"]-data["t"].min();y=data["rv"];err=data["erv"]
    x,names=nuisance(t,data["era"],data["Z"],indicators)
    n=len(t);null=fit_fixed(y,err,x);nb=2*null["nll"]+(null["rank"]+1)*np.log(n)
    fixed=fit_circular(t,y,err,x)
    circ=fit_circular(t,y,err,x,bounds=(24.,30.))
    fits=[summarise(null,n,"no_orbit",null["nll"],nb,False),
          summarise(fixed,n,"circular_fixed_27.131893d",null["nll"],nb),
          summarise(circ,n,"circular_local_search",null["nll"],nb)]
    if eccentric:
        for emax in [.3,.8]:
            ef=fit_eccentric(t,y,err,x,circ,(24.,30.),emax,SEED+int(100*emax))
            fits.append(summarise(ef,n,f"eccentric_cap_{emax}",null["nll"],nb))
    detail={"label":label,"reference_bjd":float(data["t"].min()),"span_days":float(np.ptp(t)),
            "nights":n,"nuisance_rank":int(np.linalg.matrix_rank(x)),"nuisance_columns":names,
            "era_counts":{str(k):int((data['era']==k).sum()) for k in np.unique(data['era'])},"models":fits}
    if bootstrap:
        xx=np.column_stack([x,circular(t,P0)])
        rng=np.random.default_rng(SEED)
        mean=xx@fixed["coef"];sd=np.sqrt(err**2+fixed["jitter_ms"]**2)
        amps=[]
        for _ in range(499):
            f=fit_fixed(mean+sd*rng.normal(size=n),err,xx)
            amps.append(float(np.linalg.norm(f["coef"][-2:])))
        jk=[]
        for i in range(n):
            keep=np.arange(n)!=i;f=fit_fixed(y[keep],err[keep],xx[keep])
            jk.append(float(np.linalg.norm(f["coef"][-2:])))
        detail["fixed_period_amplitude_uncertainty"]={
            "method":"conditional parametric bootstrap percentile; not a post-search confidence statement",
            "draws":len(amps),"quantiles_025_50_975_ms":np.quantile(amps,[.025,.5,.975]).tolist(),
            "amplitudes_ms":amps,"leave_one_out_amplitudes_ms":jk,
            "leave_one_out_range_ms":[min(jk),max(jk)]}
    # Full-series conditional orbit and residuals for plotting/reproduction.
    detail["series"]={"bjd":data["t"].tolist(),"rv_ms":y.tolist(),"err_ms":err.tolist(),
                      "fixed_orbit_ms":(circular(t,P0)@fixed["coef"][-2:]).tolist(),
                      "nuisance_adjusted_rv_ms":(y-x@fixed["coef"][:-2]).tolist(),
                      "residual_ms":fixed["residual"].tolist()}
    return detail


def verify_math():
    t=np.linspace(0.,100.,173);cv,sv=true_anomaly(t,7.3,0.,.4)
    assert np.allclose(cv,np.cos(2*np.pi*t/7.3+.4),atol=1e-12)
    assert np.allclose(sv,np.sin(2*np.pi*t/7.3+.4),atol=1e-12)
    cv,sv=true_anomaly(t,7.3,.79,.4)
    assert np.max(np.abs(cv*cv+sv*sv-1))<1e-12
    x=np.column_stack([np.ones(len(t)),cv+.79,sv]);truth=np.array([13.,2.1,-3.2])
    fit=profile(x@truth,np.ones(len(t)),x,0.)
    assert np.max(np.abs(fit[1]-truth))<1e-11
    return {"circular_limit":"PASS","eccentric_trigonometric_identity":"PASS","known_linear_orbit_recovery":"PASS"}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--original',type=Path,required=True)
    ap.add_argument('--rebuilt',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    protocol=Path(__file__).with_name('protocol.json')
    result={"study":"Wobble-OLP 3.5 conditional GJ798 fits","status":"executed exploratory",
            "protocol_sha256":sha(protocol),"code_sha256":sha(__file__),"python":platform.python_version(),
            "seed":SEED,"tests":verify_math(),"inputs":[],"cases":[]}
    for tag,path in [('original_olp34',args.original),('rebuilt_no_rv_clipping',args.rebuilt)]:
        d=load(path);result['inputs'].append({"label":tag,"path":str(path),"sha256":sha(path)})
        for lin in [False,True]:
            case=fit_case(d,tag+('_LIN' if lin else '_GLS'),lin,bootstrap=lin)
            result['cases'].append(case)
            (args.out/'orbit_results.json').write_text(json.dumps(result,indent=2,allow_nan=False))
            print(case['label'],[(m['model'],round(m.get('period_days',0),6),round(m.get('semiamplitude_ms',0),3),round(m.get('eccentricity',0),3),round(m['delta_bic_vs_null'],2)) for m in case['models']],flush=True)
        pre={k:(v[d['era']==np.min(d['era'])] if k!='znames' else v) for k,v in d.items()}
        result['cases'].append(fit_case(pre,tag+'_pre_upgrade_LIN',True,False,False))
    rows=[dict(case=c['label'],**{k:v for k,v in m.items() if not isinstance(v,(dict,list))}) for c in result['cases'] for m in c['models']]
    pd.DataFrame(rows).to_csv(args.out/'orbit_model_comparison.csv',index=False)
    (args.out/'orbit_results.json').write_text(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':main()
