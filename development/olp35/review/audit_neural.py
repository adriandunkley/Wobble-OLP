"""Independent read-only checks of a frozen neural experiment; no retraining."""
from pathlib import Path
import sys,hashlib,json,itertools,argparse
import numpy as np,pandas as pd
from sklearn.metrics import roc_auc_score,average_precision_score,brier_score_loss
from sklearn.preprocessing import StandardScaler
ROOT=Path(__file__).resolve().parents[3]
ap=argparse.ArgumentParser()
ap.add_argument('--run-dir',type=Path,default=ROOT/'development/olp35/neural/initial_run')
ap.add_argument('--replay-dir',type=Path,default=Path('/workspace/scratch/8c361ed0989e/neural_work'))
ap.add_argument('--output-name',default='neural_audit_checks.json')
args=ap.parse_args()
N=args.run_dir
OUT=ROOT/'development/olp35/review'
sys.path.insert(0,str(N))
from network import Fusion,transform
import torch
torch.set_num_threads(2)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
cfg=json.loads((N/'protocol.json').read_text());reported=json.loads((N/'results.json').read_text())
v2=str(cfg.get('version','1'))=='2'
r=pd.read_csv(N/'scored_candidates.csv');c=pd.read_csv(N/'simulated_cases.csv')
with np.load(N/'candidate_views.npz',allow_pickle=False) as z:views={k:z[k].copy() for k in z.files}
with np.load(N/'weights_safe.npz',allow_pickle=False) as z:weights={k:z[k].copy() for k in z.files}
result={'review_scope':'Read-only; no retraining, threshold adjustment, split change, or model selection',
 'hashes':{x:sha(N/x) for x in ['protocol.json','train_vetter.py','network.py','results.json','weights_safe.npz','scored_candidates.csv','simulated_cases.csv']}}
sets={k:set(v) for k,v in cfg['splits'].items()}
result['split_intersections']={a+'__'+b:sorted(sets[a]&sets[b]) for a,b in itertools.combinations(sets,2)}
result['inference_intersection']=sorted(set(cfg['inference_only_targets'])&set.union(*sets.values()))
result['split_counts']=[]
for split,stars in sets.items():
 rr=r[r.split.eq(split)];cc=c[c.split.eq(split)]
 assert set(rr.target)==stars and set(cc.target)==stars
 result['split_counts'].append({'split':split,'stars':len(stars),'cases':len(cc),'candidates':len(rr),
 'null_series':int((~cc.injected).sum()),'injected_series':int(cc.injected.sum()),
 'label_counts':{str(k):int(v) for k,v in rr.label.value_counts().items()},'nights':sorted(map(int,cc.nights.unique()))})
assert r.groupby('target').split.nunique().max()==1
assert r.groupby('case_id').split.nunique().max()==1
assert c.case_id.nunique()==len(c)
assert r.groupby('case_id').size().eq(2).all()
assert set(r.case_id)==set(c.case_id)
assert r.groupby('target').case_id.nunique().eq(72).all()
match=r.injected & ((r.period_days-r.true_period_days).abs()/r.true_period_days<=.02)
expected=match.to_numpy().astype(int) if v2 else np.where(match,1,np.where(r.injected,-1,0))
result['label_mismatch_count']=int(np.count_nonzero(expected!=r.label.to_numpy()))
assert result['label_mismatch_count']==0
found=r.groupby('case_id').label.apply(lambda x:(x==1).any())
assert c.set_index('case_id').candidate_match.sort_index().equals(found.sort_index())
tr=r.split.eq('train').to_numpy()&(r.label.to_numpy()>=0)
scaler=StandardScaler().fit(views['scal'][tr])
result['scaler']={'max_mean_difference':float(abs(scaler.mean_-weights['scaler_mean']).max()),
 'max_scale_difference':float(abs(scaler.scale_-weights['scaler_scale']).max()),
 'constant_training_features':[str(weights['feature_names'][i]) for i in np.flatnonzero(scaler.var_==0)]}
assert result['scaler']['max_mean_difference']==0 and result['scaler']['max_scale_difference']==0
X=transform(views['spec'],views['phase'],views['track'],views['scal'],weights['scaler_mean'],weights['scaler_scale'])
allp=[]
for m in range(5):
 net=Fusion(20);prefix=f'm{m}__';net.load_state_dict({k[len(prefix):]:torch.from_numpy(v) for k,v in weights.items() if k.startswith(prefix)});net.eval()
 parts=[]
 with torch.no_grad():
  for j in range(0,len(r),256):parts.append(torch.sigmoid(net(*[torch.tensor(a[j:j+256]) for a in X])[0]).numpy())
 allp.append(np.concatenate(parts))
pred=np.mean(allp,axis=0)
from scipy.special import expit
plr=expit(X[3]@weights['logistic_coef'].ravel()+weights['logistic_intercept'].ravel()[0])
result['safe_weights']={'object_arrays':sum(v.dtype.hasobject for v in weights.values()),'all_five_member_reload':True,
 'ensemble_max_score_difference_vs_saved_csv':float(abs(pred-r.fusion_score).max()),
 'logistic_max_score_difference_vs_saved_csv':float(abs(plr-r.logistic_score).max()),
 'array_count':len(weights)}
assert result['safe_weights']['ensemble_max_score_difference_vs_saved_csv']<1e-7
assert result['safe_weights']['logistic_max_score_difference_vs_saved_csv']<1e-7
result['independent_metrics']={}
for model in ['fusion','logistic','shuffled_fusion']:
 scores=r[model+'_score']
 mask=r.split.eq('calibration')&~r.injected
 maxima=r.loc[mask,['case_id']].assign(score=scores[mask]).groupby('case_id').score.max()
 tau=float(np.quantile(maxima,.95,method='higher'))
 assert abs(tau-reported['models'][model]['threshold'])<1e-7
 rr=r[r.split.eq('test')].copy();cc=c[c.split.eq('test')].copy();rr['accepted']=rr[model+'_score']>tau
 labelled=rr[rr.label>=0]
 accepted_any=set(rr.loc[rr.accepted,'case_id'])
 accepted_right=set(rr.loc[rr.accepted&(rr.label==1),'case_id'])
 wrong=rr.injected&(rr.label==0) if v2 else rr.label==-1
 accepted_wrong=set(rr.loc[rr.accepted&wrong,'case_id'])
 null=cc[~cc.injected];pos=cc[cc.injected]
 out={'threshold':tau,'candidate_roc_auc':float(roc_auc_score(labelled.label,labelled[model+'_score'])),
  'candidate_average_precision':float(average_precision_score(labelled.label,labelled[model+'_score'])),
  'candidate_brier':float(brier_score_loss(labelled.label,labelled[model+'_score'])),
  'labelled_candidate_count':len(labelled),'positive_candidate_count':int(labelled.label.sum()),
  'null_series':len(null),'false_positive_series':int(null.case_id.isin(accepted_any).sum()),
  'injected_series':len(pos),'correct_recovered_series':int(pos.case_id.isin(accepted_right).sum()),
  'injected_series_with_accepted_wrong_candidate':int(pos.case_id.isin(accepted_wrong).sum()),
  'injected_series_only_wrong_accepted':int(pos.case_id.isin(accepted_wrong-accepted_right).sum()),
  'injected_series_correct_and_wrong_accepted':int(pos.case_id.isin(accepted_wrong&accepted_right).sum()),
  'wrong_injected_candidates':int(wrong.sum()),'accepted_wrong_injected_candidates':int((rr.accepted&wrong).sum())}
 original=reported['models'][model]['test']
 assert out['null_series']==original['null_series'] and out['false_positive_series']==original['false_positive_series']
 assert out['injected_series']==original['injected_series'] and out['correct_recovered_series']==original['recovered_series']
 if v2:
  assert out['injected_series_with_accepted_wrong_candidate']==original['injected_series_wrong_frequency_accepted']
  assert out['injected_series_only_wrong_accepted']==original['injected_series_only_wrong']
  assert out['injected_series_correct_and_wrong_accepted']==original['injected_series_both_correct_and_wrong']
 for metric in ['candidate_roc_auc','candidate_average_precision','candidate_brier']:assert abs(out[metric]-original[metric])<1e-7
 result['independent_metrics'][model]=out
result['sham_reverse_auc']=1-result['independent_metrics']['shuffled_fusion']['candidate_roc_auc']
# Independently inspect representative local-track matrix dimensions and nested leakage.
sys.path.insert(0,str(ROOT/'development/olp34'))
from nested import base
from full_library import FullNested
with np.load(args.replay_dir/'GJ776_replay.npz',allow_pickle=False) as z:
 t=z['t'];era=z['era'];err=z['erv'];Z=z['Z_0'];y=z['y_0'][0]
A=base(t,era);xx=np.column_stack([A,Z,np.cos(2*np.pi*t/27.131893),np.sin(2*np.pi*t/27.131893)])
segments=np.array_split(np.arange(len(t)),min(8,max(1,len(t)//12)))
if not v2:
 result['representative_track_ranks']=[{'n':len(ii),'columns':xx.shape[1],'rank':int(np.linalg.matrix_rank(xx[ii])),'residual_dof':int(len(ii)-np.linalg.matrix_rank(xx[ii]))} for ii in segments]
else:
 valid=r.track_valid.astype(bool)
 result['joint_track_rank_checks']={'candidate_count':len(r),'valid_count':int(valid.sum()),'invalid_masked_count':int((~valid).sum()),
  'minimum_valid_residual_dof':int(r.loc[valid,'track_residual_dof'].min()),
  'minimum_valid_rank_track':int(r.loc[valid,'track_rank_track'].min()),
  'valid_track_rank_equals_columns':bool((r.loc[valid,'track_rank_track']==r.loc[valid,'track_track_columns']).all()),
  'invalid_tracks_all_zero':bool((views['track'][~valid.to_numpy()]==0).all())}
 assert (r.loc[valid,'track_residual_dof']>0).all() and result['joint_track_rank_checks']['valid_track_rank_equals_columns'] and result['joint_track_rank_checks']['invalid_tracks_all_zero']
model=FullNested(t,Z,A,err);S,_=model.smoother(y);changes=[]
for te,_,_,_ in model.folds:
 y2=y.copy();y2[te]+=100*np.sin(np.arange(te.sum())+1);S2,_=model.smoother(y2)
 changes.append(float(abs((S2@y2)[te]-(S@y)[te]).max()))
result['independent_outer_group_leakage_test']={'replay':'GJ776_replay.npz template0 case0','fold_changes':changes,'maximum':max(changes)}
assert max(changes)<1e-10
(OUT/args.output_name).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
print(json.dumps(result,indent=2))
