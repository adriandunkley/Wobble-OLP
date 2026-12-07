"""Standalone scientific figures, using the fitted real measurements and stored results."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from full_library import FullNested
from nested import base,grid,scan,fit_wls
from real_harps import FixedScan

root=Path(sys.argv[1]);out=Path(__file__).parent;fig=out/'figures';fig.mkdir(exist_ok=True)
D=pd.read_csv(out/'candidates.csv')
for target,suffix,planet in [('HD103720','2','HD 103720 b'),('GJ436','','GJ 436 b'),('GJ551','','Proxima Cen b')]:
    row=D[(D.target==target)&(D.method=='split')&(D.planet_match==planet)].iloc[0]
    with np.load(root/f'stars{suffix}'/(target+'.npz'),allow_pickle=False) as d:t,Z,y,e,era=(d[k] for k in ('t','Z','rv','erv','era'))
    t=t-t.min();P=row.period_days;w=1/e**2;A=base(t,era);m=FullNested(t,Z,A,e);S,_=m.smoother(y);T=np.eye(len(t))-S
    B=np.column_stack([np.cos(2*np.pi*t/P),np.sin(2*np.pi*t/P)]);X=np.column_stack([A,B]);b=fit_wls(T@X,T@y,w);adjusted=y-A@b[:-2]-S@(y-X@b);phase=(t/P)%1;ph=np.linspace(0,1,400);pred=b[-2]*np.cos(2*np.pi*ph)+b[-1]*np.sin(2*np.pi*ph)
    plt.figure(figsize=(8.5,5.0));plt.errorbar(phase,adjusted,yerr=e,fmt='.',alpha=.65,ms=5,label='Corrected nightly velocities (formal measurement errors)');plt.plot(ph,pred,lw=2,label='Fitted circular orbital signal');plt.xlabel('Orbital phase (cycles)');plt.ylabel('Corrected radial velocity (m/s)');plt.title(f'{planet}: real HARPS velocities folded at {P:.6f} days\nExploratory model-based p = {row.p_model:.3f}; catalogue period = {row.archive_period_days:.6f} d',fontsize=12);plt.legend(fontsize=8);plt.grid(alpha=.18);plt.figtext(.01,.015,'Source: Adrian Dunkley | Wobble-OLP 3.4 retrospective analysis | HARPS RVBank v2; NASA Exoplanet Archive (2026-12-06).',fontsize=7);plt.tight_layout(rect=(0,.045,1,1));plt.savefig(fig/f'{target}_phase_fold.png',dpi=180);plt.close()
with np.load(root/'stars2/GJ798.npz',allow_pickle=False) as d:t,Z,y,e,era=(d[k] for k in ('t','Z','rv','erv','era'))
t=t-t.min();A=base(t,era);X=np.column_stack([A,Z]);f,DD=grid(t,oversample=5);m=FullNested(t,Z,A,e);S,_=m.smoother(y);w=1/e**2
plt.figure(figsize=(8.5,5));pp=1/f;mask=(pp>10)&(pp<60);plt.plot(pp[mask],FixedScan(A,DD,w)(y)[mask],label='GLS');plt.plot(pp[mask],FixedScan(X,DD,w)(y)[mask],label='Linear activity decorrelation');plt.plot(pp[mask],scan(y,A,DD,w,S)[mask],label='Nested OLP');plt.axvline(27.131893,ls='--',label='27.13 d baseline-only signal');plt.title('GJ 798: the 27-day signal is not consistently recovered\nReal HARPS radial velocities; 65 nights',fontsize=12);plt.xlabel('Trial period (days)');plt.ylabel('Fractional weighted residual variance reduction');plt.legend(fontsize=8);plt.grid(alpha=.18);plt.figtext(.01,.015,'Source: Adrian Dunkley | Wobble-OLP 3.4 retrospective analysis | HARPS RVBank v2.',fontsize=8);plt.tight_layout(rect=(0,.045,1,1));plt.savefig(fig/'GJ798_periodogram.png',dpi=180);plt.close()
