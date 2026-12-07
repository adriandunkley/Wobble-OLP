"""Post hoc diagnostics on the two baseline-only unlabelled signals. Not blind."""
import json,sys
from pathlib import Path
import numpy as np
from real_harps import FixedScan,base,grid,fit_wls,fit_at
from full_library import FullNested
from nested import scan

def load(root,name):
    with np.load(root/'stars2'/(name+'.npz'),allow_pickle=False) as d:
        t,Z,y,e,era=(d[k] for k in ('t','Z','rv','erv','era'));names=d['znames'].tolist();activity=d['is_activity'].astype(bool)
    return t-t.min(),Z,y,e,era,names,activity

def run(root):
    out={}
    t,Z,y,e,era,names,act=load(root,'HD103720');A=base(t,era);w=1/e**2;X=np.column_stack([A,Z]);f,D=grid(t,oversample=5);i=np.argmin(abs(f-1/5.435125));g=1/4.5557
    known=np.column_stack([np.cos(2*np.pi*t*g),np.sin(2*np.pi*t*g),np.cos(4*np.pi*t*g),np.sin(4*np.pi*t*g)]);X1=np.column_stack([X,known]);p0=FixedScan(X,D,w)(y);p1=FixedScan(X1,D,w)(y);k0=np.linalg.norm(fit_at(t,y,X,w,1/5.435125)[1]);k1=np.linalg.norm(fit_at(t,y,X1,w,1/5.435125)[1]);delta=abs(1/5.435125-g);window=abs(np.exp(2j*np.pi*t*delta).mean())**2
    out['HD103720']={'candidate_days':5.435125,'known_days':4.5557,'lin_power_before':float(p0[i]),'lin_power_after_known_orbit_and_first_harmonic':float(p1[i]),'amplitude_before_ms':float(k0),'amplitude_after_ms':float(k1),'spectral_window_power_at_frequency_difference':float(window),'frequency_difference_period_days':float(1/delta),'residual_rms_ms':float(np.std(y-X1@fit_wls(X1,y,w)))}
    t,Z,y,e,era,names,act=load(root,'GJ798');A=base(t,era);X=np.column_stack([A,Z]);w=1/e**2;f,D=grid(t,oversample=5);p0=FixedScan(A,D,w)(y);p1=FixedScan(X,D,w)(y);m=FullNested(t,Z,A,e);S,_=m.smoother(y);p2=scan(y,A,D,w,S);P=27.131893;i=np.argmin(abs(f-1/P));b=np.column_stack([np.cos(2*np.pi*t/P),np.sin(2*np.pi*t/P)]);X1=np.column_stack([X,b]);activity=[]
    for j in np.flatnonzero(act):
        v=FixedScan(A,D,w)(Z[:,j]);activity.append({'indicator':names[j],'peak_period_days':float(1/f[v.argmax()]),'power_at_candidate':float(v[i]),'relative_power':float(v[i]/max(v.max(),1e-12))})
    halves=[]
    for ii in np.array_split(np.argsort(t),2):
        s0=FixedScan(X[ii],D[ii],w[ii])(y[ii]);peak=s0.argmax();bb=fit_wls(X1[ii],y[ii],w[ii])[-2:];halves.append({'nights':len(ii),'best_period_days':float(1/f[peak]),'candidate_power':float(s0[i]),'candidate_amplitude_ms':float(np.linalg.norm(bb))})
    out['GJ798']={'candidate_days':P,'nights':len(t),'baseline_days':float(np.ptp(t)),'lin_power':float(p1[i]),'gls_power':float(p0[i]),'nested_power':float(p2[i]),'strongest_lin_period_days':float(1/f[p1.argmax()]),'strongest_gls_period_days':float(1/f[p0.argmax()]),'strongest_nested_period_days':float(1/f[p2.argmax()]),'activity':activity,'halves':halves,'lin_null_rms_ms':float(np.std(y-X@fit_wls(X,y,w))),'lin_orbit_rms_ms':float(np.std(y-X1@fit_wls(X1,y,w)))}
    return out
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=2))
