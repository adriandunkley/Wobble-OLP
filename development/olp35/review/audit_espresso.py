from pathlib import Path
import sys,json,hashlib
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[1]
E=ROOT/'espresso';sys.path.insert(0,str(E))
from espresso_control import bin_nightly
raw=ROOT/'espresso/inputs/proxima_espresso_faria2022.csv'
f=pd.read_csv(raw);reported=json.loads((E/'results/espresso_results.json').read_text());out={}
assert len(f)==114 and f.bjd.nunique()==114
assert hashlib.sha256(raw.read_bytes()).hexdigest()==reported['input_sha256']
for kind in ['tm','ccf']:
 b=bin_nightly(f,kind);saved=pd.read_csv(E/f'results/proxima_{kind}_nightly.csv')
 pd.testing.assert_frame_equal(b,saved,check_exact=False,atol=1e-9,rtol=1e-12)
 t=b.bjd.to_numpy();tc=(t-t.mean())/np.ptp(t);segments=b.segment.to_numpy()
 A=np.column_stack([np.ones(len(t)),tc,tc*tc]+[(segments==s).astype(float) for s in np.unique(segments)[1:]])
 z=b.fwhm_ms.to_numpy().copy()
 for s in np.unique(segments):z[segments==s]-=np.mean(z[segments==s])
 X=np.column_stack([A,(z-z.mean())/z.std()])
 r=next(x for x in reported['runs'] if x['reduction']==kind)
 matched=[{k:x[k] for k in ['method','period_days','amplitude_ms','p_model']} for x in r['rows'] if x['matches_proxima_b']]
 out[kind]={'input_exposures':int(b.exposures.sum()),'nightly_rows':len(b),'segment_nights':b.segment.value_counts().to_dict(),'nuisance_columns':A.shape[1],'nuisance_rank':int(np.linalg.matrix_rank(A)),'linear_indicator_design_rank':int(np.linalg.matrix_rank(X)),'matches_proxima_b':matched}
 assert len(b)==97 and b.exposures.sum()==114 and np.linalg.matrix_rank(A)==5
out['scope']='Code and input/binning/result consistency audit; did not rerun 3-family Monte Carlo control.'
out['ref_draws_per_family']=reported['n_ref'];out['cal_draws_per_family']=reported['n_cal'];out['minimum_model_rank_p']=1/(reported['n_cal']+1)
(ROOT/'review/espresso_audit_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
