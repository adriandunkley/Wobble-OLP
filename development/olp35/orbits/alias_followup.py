"""Check HD103720's prior unlabelled peak against the known Keplerian signal."""
import argparse,json
from pathlib import Path
import numpy as np
from orbit_followup import load,nuisance,fit_fixed,fit_circular,fit_eccentric,circular,true_anomaly,sha,SEED

def run(path):
    d=load(path);t=d['t']-d['t'].min();y=d['rv'];e=d['erv']
    x,names=nuisance(t,d['era'],d['Z'],True)
    baseline=fit_fixed(y,e,x)
    before=fit_circular(t,y,e,x,period=5.435125)
    circ=fit_circular(t,y,e,x,bounds=(4.50,4.61),period=4.5557)
    known=fit_eccentric(t,y,e,x,circ,(4.50,4.61),.8,SEED)
    cv,sv=true_anomaly(t,known['period_days'],known['eccentricity'],known['mean_anomaly_reference_rad'])
    xknown=np.column_stack([x,cv+known['eccentricity'],sv])
    after=fit_circular(t,y,e,xknown,period=5.435125)
    return {'input_sha256':sha(path),'nights':len(t),'nuisance_rank':int(np.linalg.matrix_rank(x)),
            'known_keplerian':{k:known[k] for k in ['period_days','eccentricity','omega_rad','mean_anomaly_reference_rad','jitter_ms','nll','success']},
            'known_semiamplitude_ms':float(np.linalg.norm(known['coef'][-2:])),
            'candidate_period_days':5.435125,
            'candidate_amplitude_before_known_ms':float(np.linalg.norm(before['coef'][-2:])),
            'candidate_amplitude_after_known_ms':float(np.linalg.norm(after['coef'][-2:])),
            'known_model_residual_rms_ms':float(np.sqrt(np.mean(known['residual']**2))),
            'after_alias_residual_rms_ms':float(np.sqrt(np.mean(after['residual']**2))),
            'note':'The added alias fit holds known-orbit P/e/mean-anomaly fixed, then jointly refits its two linear Keplerian coefficients, nuisance coefficients, alias coefficients and jitter. Post-selection diagnostic; no independent planet test.'}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--original',type=Path,required=True);ap.add_argument('--rebuilt',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    out={'code_sha256':sha(__file__),'helper_sha256':sha(Path(__file__).with_name('orbit_followup.py')),'protocol_sha256':sha(Path(__file__).with_name('protocol.json')),
         'original':run(a.original),'rebuilt':run(a.rebuilt)}
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
