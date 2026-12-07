"""Post hoc scores near the two previously reported periods.

These frequencies were specified by the preceding HARPS study; they are not
the automatic two-candidate selection used in the simulated operating point.
Consequently the simulation false-positive rate does not apply to these rows.
"""
import argparse,json
from pathlib import Path
import numpy as np
import torch
from train_vetter import HERE,Features,sha
from network import Fusion,transform

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cadence-dir',required=True);a=ap.parse_args()
    torch.set_num_threads(2)
    with np.load(HERE/'weights_safe.npz',allow_pickle=False) as d:w={k:d[k].copy() for k in d.files}
    nets=[]
    for i in range(5):
        net=Fusion(20);prefix=f'm{i}__';net.load_state_dict({k[len(prefix):]:torch.from_numpy(v) for k,v in w.items() if k.startswith(prefix)});net.eval();nets.append(net)
    out=[]
    for name,period in [('GJ798',27.131893),('HD103720',5.435125),('HD103720',4.5557)]:
        path=Path(a.cadence_dir)/f'{name}.npz'
        with np.load(path,allow_pickle=False) as z:t,e,era,Z,y=(z[k].copy() for k in ['t','erv','era','Z','rv']);names=z['znames'].tolist();act=z['is_activity'].astype(bool)
        ix=np.unique(np.rint(np.linspace(0,len(t)-1,min(90,len(t)))).astype(int));t,e,era,Z,y=t[ix],e[ix],era[ix],Z[ix],y[ix];t=t-t.min()
        ctx=Features(t,e,era,Z,names,act);S,c=ctx.nested.smoother(y)
        from nested import scan
        powers=np.array([ctx.fp0(y),ctx.fp1(y),scan(y,ctx.A,ctx.D,ctx.w,S)])
        j=np.argmin(abs(ctx.f-1/period));candidate=ctx.one(y,S,c,powers,j,2 if period<200 else 0)
        arr={k:np.array([candidate[k]]) for k in ['spec','phase','track','scal']}
        X=transform(arr['spec'],arr['phase'],arr['track'],arr['scal'],w['scaler_mean'],w['scaler_scale'])
        with torch.no_grad():p=[float(torch.sigmoid(net(*[torch.tensor(v) for v in X])[0])[0]) for net in nets]
        out.append({'target':name,'requested_period_days':period,'locally_refined_period_days':candidate['period'],'neural_score':float(np.mean(p)),
                    'ensemble_scores':p,'nights':len(t),'input_sha256':sha(path),'automatic_selection':False,
                    'interpretation':'post hoc simulator-trained ranking score; not a planet probability; simulated automatic-search FPR does not apply'})
    (HERE/'requested_period_scores.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
