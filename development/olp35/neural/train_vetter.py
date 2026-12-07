"""Corrected-feature neural vetter experiment. All labels are simulated truth.

No real radial velocities enter training. The original CNN/GRU architecture is
retained; historical features, training labels and checkpoints are not reused.
"""
from __future__ import annotations
import argparse, hashlib, json, math, os, platform, sys, time, warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / 'olp34'))
from full_library import FullNested
from nested import base, fit_wls, grid, scan
from real_harps import FixedScan, fit_at

INDICATORS = ['CRX','dLW','Halpha','NaD1','NaD2','FWHM_DRS','CONTRAST_DRS','BIS','RHKp']
FEATURES = ['log_period_days','log_cycles','log_nights','gls_power','lin_power','nested_power',
            'lin_minus_gls_power','nested_minus_gls_power','log_amplitude_error_ratio',
            'log_amplitude_residual_rms_ratio','maximum_indicator_power',
            'window_power_at_candidate','phase_coverage','half_phase_cosine',
            'half_amplitude_ratio','half_comparison_valid','two_era_balance',
            'log_error_cv_plus_one','nested_mean_coefficient_sum','log_mean_cadence_days']

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def stable(s): return int(hashlib.sha256(str(s).encode()).hexdigest()[:15],16)
def norm(x): return (x-np.mean(x))/max(float(np.std(x)),1e-10)

def joint_track(t,y,X,w,T,freq,psi,amplitude):
    """Fit one global nuisance model jointly with all segment amplitudes.

    Return a masked track if its residualised sinusoid design is not identified.
    The conditional WLS errors do not account for learning T or correlated noise.
    """
    n=len(t);segments=np.array_split(np.arange(n),min(8,max(1,n//12)))
    cr=np.cos(2*np.pi*t*freq-psi);sr=np.sin(2*np.pi*t*freq-psi)
    D=np.zeros((n,2*len(segments)))
    for g,ix in enumerate(segments):D[ix,2*g]=cr[ix];D[ix,2*g+1]=sr[ix]
    sw=np.sqrt(w);xw=sw[:,None]*(T@X);dw=sw[:,None]*(T@D);yw=sw*(T@y)
    U,s,_=np.linalg.svd(xw,full_matrices=False);rank_x=int(np.count_nonzero(s>1e-10*s[0]));Q=U[:,:rank_x]
    M=dw-Q@(Q.T@dw);r=yw-Q@(Q.T@yw)
    u,ss,vt=np.linalg.svd(M,full_matrices=False);rank_d=int(np.count_nonzero(ss>max(1e-10*ss[0],1e-12)))
    dof=n-rank_x-rank_d;track=np.zeros((8,6))
    info={'rank_nuisance':rank_x,'rank_track':rank_d,'track_columns':D.shape[1],'residual_dof':dof,'valid':bool(rank_d==D.shape[1] and dof>0)}
    if not info['valid']:return track,info
    b=(vt.T/ss)@(u.T@r);residual=r-M@b
    variance=float((residual@residual)/dof)
    se=np.sqrt(np.maximum(((vt.T/ss**2)@vt).diagonal()*variance,0))
    for g,ix in enumerate(segments):
        track[g]=[*(b[2*g:2*g+2]/max(amplitude,1e-6)),*(se[2*g:2*g+2]/max(amplitude,1e-6)),float(np.mean(t[ix])/np.ptp(t)),1.]
    track[:,:4]=np.clip(track[:,:4],-10,10)
    return track,info

def kepler(t, period, ecc, omega, m0):
    m=(2*np.pi*t/period+m0+np.pi)%(2*np.pi)-np.pi
    e=m.copy()
    for _ in range(20):
        delta=(e-ecc*np.sin(e)-m)/(1-ecc*np.cos(e));e-=delta
        if np.max(abs(delta))<1e-12:break
    nu=2*np.arctan2(np.sqrt(1+ecc)*np.sin(e/2),np.sqrt(1-ecc)*np.cos(e/2))
    return np.cos(nu+omega)+ecc*np.cos(omega)

class Features:
    def __init__(self,t,e,era,Z,names,act):
        self.t,self.e,self.era,self.Z=t,e,era,Z
        self.A=base(t,era);self.X=np.column_stack([self.A,Z]);self.w=1/e**2
        self.f,self.D=grid(t,oversample=3);self.P=1/self.f
        self.fp0=FixedScan(self.A,self.D,self.w);self.fp1=FixedScan(self.X,self.D,self.w)
        self.nested=FullNested(t,Z,self.A,e)
        self.bands=[np.flatnonzero((self.P>=a)&(self.P<b)) for a,b in zip([2,5,10,20,35,60,100,200],[5,10,20,35,60,100,200,np.inf])]
        self.bands=[a for a in self.bands if len(a)]
        self.slot=[next((j for j,n in enumerate(names) if n==s and act[j]),-1) for s in INDICATORS]
        self.ind_scan=np.array([self.fp0(Z[:,j]) if j>=0 else np.zeros(len(self.f)) for j in self.slot])
        self.n=len(t);self.span=np.ptp(t);self.df=self.f[1]-self.f[0]

    def evaluate(self,y):
        S,c=self.nested.smoother(y)
        ps=np.array([self.fp0(y),self.fp1(y),scan(y,self.A,self.D,self.w,S)])
        choices=[]
        for band in self.bands:
            source=0 if self.P[band].min()>=200 else 2
            i=band[np.argmax(ps[source,band])]
            choices.append((ps[source,i],i,source))
        choices=sorted(choices,reverse=True)[:2]
        return [self.one(y,S,c,ps,i,source) for _,i,source in choices]

    def one(self,y,S,coef,ps,i,source):
        t,e,A,Z,w=self.t,self.e,self.A,self.Z,self.w
        ss=S if source==2 else None
        f0=self.f[i];lo=max(self.f[0],f0-self.df);hi=min(self.f[-1],f0+self.df)
        opt=minimize_scalar(lambda f:fit_at(t,y,A,w,f,ss)[0],bounds=(lo,hi),method='bounded',options={'xatol':self.df*1e-5})
        freq=float(opt.x);period=1/freq
        T=np.eye(self.n) if ss is None else np.eye(self.n)-ss
        d=np.column_stack([np.cos(2*np.pi*t*freq),np.sin(2*np.pi*t*freq)])
        beta=fit_wls(T@np.column_stack([A,d]),T@y,w)
        ab=beta[-2:];K=float(np.linalg.norm(ab));psi=float(np.arctan2(ab[1],ab[0]))
        residual=T@(y-A@fit_wls(T@A,T@y,w))
        after=T@(y-np.column_stack([A,d])@beta)
        rms=max(float(np.sqrt(np.average(after**2,weights=w))),1e-8)
        half=[]
        for ii in np.array_split(np.arange(self.n),2):
            xx=np.column_stack([self.X[ii],d[ii]])
            if len(ii)<xx.shape[1]+3:break
            half.append(fit_wls(xx,y[ii],w[ii])[-2:])
        valid=len(half)==2 and min(np.linalg.norm(v) for v in half)>1e-8
        hc=float(np.dot(*half)/(np.linalg.norm(half[0])*np.linalg.norm(half[1]))) if valid else 0.
        hr=float(min(np.linalg.norm(v) for v in half)/max(np.linalg.norm(v) for v in half)) if valid else 0.
        ph=(t*freq-psi/(2*np.pi))%1
        bins=np.minimum((ph*24).astype(int),23);cnt=np.bincount(bins,minlength=24)
        phase=np.zeros((11,24));phase[0]=np.bincount(bins,weights=residual/e,minlength=24)/np.sqrt(np.maximum(cnt,1))
        phase[1]=cnt*24/self.n
        for j,k in enumerate(self.slot):
            if k>=0:phase[2+j]=np.bincount(bins,weights=norm(Z[:,k]),minlength=24)/np.sqrt(np.maximum(cnt,1))
        phase=np.clip(phase,-10,10)
        track,track_info=joint_track(t,y,self.X,w,T,freq,psi,K)
        rows=[]
        for centre in [freq/2,freq,2*freq]:
            ff=np.maximum(centre+self.df*np.arange(-32,33),1e-6)
            dd=np.stack([np.cos(2*np.pi*t[:,None]*ff),np.sin(2*np.pi*t[:,None]*ff)],axis=-1)
            fpg=FixedScan(A,dd,w)
            rows.extend([scan(y,A,dd,w,S),fpg(y)])
            rows.extend([fpg(Z[:,k]) if k>=0 else np.zeros(65) for k in self.slot])
        win=np.abs((w[None,:]*np.exp(2j*np.pi*self.df*np.arange(-32,33)[:,None]*t)).sum(1))**2/w.sum()**2
        rows.append(win);spec=np.asarray(rows)
        scalar=np.array([np.log10(period),np.log10(self.span/period),np.log10(self.n),*ps[:,i],ps[1,i]-ps[0,i],ps[2,i]-ps[0,i],
                         np.log1p(K/np.median(e)),np.log1p(K/rms),float(self.ind_scan[:,i].max()),
                         float(abs(np.average(np.exp(2j*np.pi*t*freq),weights=w))**2),np.unique((ph*10).astype(int)).size/10,
                         np.clip(hc,-1,1),hr,float(valid),float(4*np.mean(self.era)*(1-np.mean(self.era))),
                         np.log1p(np.std(e)/np.mean(e)),float(coef.sum(1).mean()),np.log10(self.span/self.n)])
        assert len(scalar)==20 and np.isfinite(scalar).all()
        return {'period':period,'amplitude_ms':K,'source':'nested' if source==2 else 'GLS','power':float(ps[source,i]),
                'spec':spec.astype('float32'),'phase':phase.astype('float32'),'track':track.astype('float32'),'scal':scalar.astype('float32'),
                'track_info':track_info}

def simulate_star(target,split,cadence_dir,output_dir,cfg):
    started=time.time();rng=np.random.default_rng(stable(cfg.get('simulation_seed_salt','OLP35-neural-')+target))
    p=Path(cadence_dir)/f'{target}.npz'
    with np.load(p,allow_pickle=False) as z:t,e,era=(z[k].copy() for k in ['t','erv','era'])
    ii=np.unique(np.rint(np.linspace(0,len(t)-1,min(len(t),cfg['max_nights']))).astype(int))
    t,e,era=t[ii],e[ii],era[ii];t=t-t.min();n=len(t);span=float(np.ptp(t));med=float(np.median(e))
    rows=[];cases=[];views={k:[] for k in ['spec','phase','track','scal']};replay={'t':t,'erv':e,'era':era,'full_row_indices':ii}
    for temp in range(cfg['templates_per_star']):
        family=cfg['families'][temp%3];prot=float(np.exp(rng.uniform(np.log(8),np.log(min(100,span/3)))))
        dt=t[:,None]-t[None,:]
        if family=='persistent':
            phase0=rng.uniform(0,2*np.pi);g=norm(np.sin(2*np.pi*t/prot+phase0)+.3*np.cos(4*np.pi*t/prot+phase0));h=norm(np.cos(2*np.pi*t/prot+phase0))
        else:
            lam=prot*rng.uniform(1,6)
            cov=np.exp(-abs(dt)/lam-2*np.sin(np.pi*dt/prot)**2)+1e-8*np.eye(n)
            L=np.linalg.cholesky(cov);g=norm(L@rng.normal(size=n));h=norm(L@rng.normal(size=n))
        Z=np.column_stack([norm(g+rng.normal(size=n)*.5),norm(h+rng.normal(size=n)*.6),norm(g+.2*h+rng.normal(size=n)*.3),
                           norm(g*g+rng.normal(size=n)*.5),norm(g+.5*h+rng.normal(size=n)*.7),norm(h+rng.normal(size=n)),
                           norm(g*h+rng.normal(size=n)),norm(rng.normal(size=n)),norm(rng.normal(size=n))])
        ctx=Features(t,e,era,Z,INDICATORS,np.ones(9,bool));ys=[]
        act=norm(g+.5*h+.25*g*h) if family!='white' else np.zeros(n)
        replay[f'Z_{temp}']=Z
        for case in range(cfg['scenarios_per_template']):
            injected=bool(case%2);activity_scale=float(np.exp(rng.uniform(np.log(.5),np.log(4))))
            jitter=med*rng.uniform(.3,1.5);sigma=float(np.sqrt(med**2+jitter**2+(activity_scale*med)**2/2))
            y=act*activity_scale*med+rng.normal(size=n)*np.sqrt(e**2+jitter**2)+2*med*era
            y+=med*(rng.normal()*(t/span-.5)+.5*rng.normal()*(t/span-.5)**2)
            period,K,ecc,snr=None,None,None,None
            if injected:
                period=float(np.exp(rng.uniform(np.log(2.5),np.log(min(1500,span/2)))))
                snr=float(np.exp(rng.uniform(np.log(3),np.log(60))));K=snr*sigma/np.sqrt(n/2)
                ecc=0. if rng.uniform()<.5 else float(rng.uniform(0,.7))
                y+=K*kepler(t,period,ecc,*rng.uniform(0,2*np.pi,2))
            cid=f'{target}:{temp}:{case}';ys.append(y.copy())
            candidates=ctx.evaluate(y);found=False
            for rank,c in enumerate(candidates):
                matched=bool(injected and abs(c['period']-period)/period<=.02);found|=matched
                label=int(matched)
                rows.append({'target':target,'split':split,'case_id':cid,'template':temp,'family':family,'injected':injected,'label':label,
                             'candidate_rank':rank,'period_days':c['period'],'amplitude_ms':c['amplitude_ms'],'source':c['source'],'power':c['power'],
                             'true_period_days':period,'true_amplitude_ms':K,'true_eccentricity':ecc,'design_snr':snr,
                             **{'track_'+k:v for k,v in c['track_info'].items()}})
                for k in views:views[k].append(c[k])
            cases.append({'target':target,'split':split,'case_id':cid,'family':family,'injected':injected,'true_period_days':period,'true_eccentricity':ecc,
                          'design_snr':snr,'nights':n,'candidate_match':found})
        replay[f'y_{temp}']=np.asarray(ys)
    out=Path(output_dir);out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(rows).to_csv(out/f'{target}_candidates.csv',index=False)
    pd.DataFrame(cases).to_csv(out/f'{target}_cases.csv',index=False)
    np.savez_compressed(out/f'{target}_views.npz',**{k:np.asarray(v) for k,v in views.items()})
    np.savez_compressed(out/f'{target}_replay.npz',**replay)
    return {'target':target,'split':split,'nights':n,'candidates':len(rows),'cases':len(cases),'cadence_file_sha256':sha(p),'seconds':time.time()-started}

def generate(args,cfg):
    work=Path(args.work);work.mkdir(exist_ok=True,parents=True)
    jobs=[(star,split) for split,stars in cfg['splits'].items() for star in stars]
    completed=[];failures=[]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futures={ex.submit(simulate_star,s,g,args.cadence_dir,work,cfg):(s,g) for s,g in jobs}
        for fut in as_completed(futures):
            s,g=futures[fut]
            try:
                r=fut.result();completed.append(r);print('SIM_OK',s,g,r['cases'],round(r['seconds'],1),flush=True)
            except Exception as exc:failures.append({'target':s,'error':repr(exc)});print('SIM_FAIL',s,repr(exc),flush=True)
            (HERE/'generation_report.json').write_text(json.dumps({'completed':completed,'failures':failures},indent=2))
    if failures:raise RuntimeError(f'{len(failures)} failed stars; training refused')
    arrays={k:[] for k in ['spec','phase','track','scal']};rows=[];cases=[]
    for s,g in jobs:
        rows.append(pd.read_csv(work/f'{s}_candidates.csv'));cases.append(pd.read_csv(work/f'{s}_cases.csv'))
        with np.load(work/f'{s}_views.npz',allow_pickle=False) as d:
            for k in arrays:arrays[k].append(d[k])
    np.savez_compressed(HERE/'candidate_views.npz',**{k:np.concatenate(v) for k,v in arrays.items()})
    pd.concat(rows,ignore_index=True).to_csv(HERE/'simulated_candidates.csv',index=False)
    pd.concat(cases,ignore_index=True).to_csv(HERE/'simulated_cases.csv',index=False)

def train_member(X,y,Xv,yv,seed,epochs):
    import torch
    from network import Fusion,augment
    torch.set_num_threads(2);torch.manual_seed(seed);rng=np.random.default_rng(seed)
    net=Fusion(X[3].shape[1]);opt=torch.optim.AdamW(net.parameters(),lr=.002,weight_decay=.001)
    sched=torch.optim.lr_scheduler.OneCycleLR(opt,max_lr=.003,total_steps=epochs*int(np.ceil(len(y)/128)))
    lossf=torch.nn.BCEWithLogitsLoss();yt=torch.tensor(y,dtype=torch.float32);tv=[torch.tensor(v) for v in Xv]
    best=float('inf');state=None;history=[]
    for ep in range(epochs):
        net.train();spec,phase,track=augment(*X[:3],rng);perm=rng.permutation(len(y))
        for j in range(0,len(y),128):
            ix=perm[j:j+128];out,branch,_=net(torch.tensor(spec[ix]),torch.tensor(phase[ix]),torch.tensor(track[ix]),torch.tensor(X[3][ix]))
            loss=lossf(out,yt[ix])+.3*sum(lossf(v,yt[ix]) for v in branch)
            opt.zero_grad();loss.backward();opt.step();sched.step()
        net.eval()
        with torch.no_grad():vl=float(lossf(net(*tv)[0],torch.tensor(yv,dtype=torch.float32)))
        history.append(vl)
        if ep>=10 and vl<best:best=vl;state={k:v.detach().clone() for k,v in net.state_dict().items()};best_epoch=ep+1
    net.load_state_dict(state);return net,{'seed':seed,'best_epoch':best_epoch,'tuning_loss':best,'history':history}

def score_net(net,X):
    import torch
    out=[];net.eval()
    with torch.no_grad():
        for j in range(0,len(X[0]),256):
            out.append(torch.sigmoid(net(*[torch.tensor(a[j:j+256]) for a in X])[0]).numpy())
    return np.concatenate(out)

def metrics(rows,cases,p,tau,split):
    ix=rows.split.eq(split).to_numpy();lab=ix&(rows.label.to_numpy()>=0)
    y=rows.label.to_numpy()[lab];pred=p[lab]
    sub=rows.loc[ix,['case_id','label','injected','target']].copy();sub['accepted']=p[ix]>tau
    agg=sub.groupby('case_id').agg(any_accepted=('accepted','any'))
    positive=sub[(sub.label==1)&sub.accepted].case_id.unique()
    wrong=sub[(sub.label==0)&sub.injected&sub.accepted].case_id.unique()
    c=cases[cases.split.eq(split)].copy();c['any_accepted']=c.case_id.map(agg.any_accepted).fillna(False)
    c['recovered']=c.case_id.isin(positive)
    c['wrong_frequency_accepted']=c.case_id.isin(wrong)
    neg=c[~c.injected];pos=c[c.injected]
    return {'candidate_roc_auc':float(roc_auc_score(y,pred)),'candidate_average_precision':float(average_precision_score(y,pred)),
            'candidate_brier':float(brier_score_loss(y,pred)),'labelled_candidates':int(lab.sum()),'positive_candidates':int(y.sum()),
            'null_series':len(neg),'false_positive_series':int(neg.any_accepted.sum()),'false_positive_fraction':float(neg.any_accepted.mean()),
            'injected_series':len(pos),'recovered_series':int(pos.recovered.sum()),'recovery_fraction':float(pos.recovered.mean()),
            'injected_series_wrong_frequency_accepted':int(pos.wrong_frequency_accepted.sum()),
            'injected_series_wrong_frequency_fraction':float(pos.wrong_frequency_accepted.mean()),
            'injected_series_both_correct_and_wrong':int((pos.recovered&pos.wrong_frequency_accepted).sum()),
            'injected_series_only_wrong':int((~pos.recovered&pos.wrong_frequency_accepted).sum()),
            'candidate_selection_recovery_fraction':float(pos.candidate_match.mean())},c

def boot_group(c,seed=2026120700,nboot=2000):
    rng=np.random.default_rng(seed);names=c.target.unique();out=[]
    for _ in range(nboot):
        names2=rng.choice(names,len(names),replace=True);b=pd.concat([c[c.target==s] for s in names2],ignore_index=True)
        out.append([b.loc[~b.injected,'any_accepted'].mean(),b.loc[b.injected,'recovered'].mean()])
    a=np.quantile(out,[.025,.975],axis=0)
    return {'false_positive_fraction_95_percentile':[float(x) for x in a[:,0]],'recovery_fraction_95_percentile':[float(x) for x in a[:,1]],'resamples':nboot,'unit':'star','n_groups':len(names)}

def train(args,cfg):
    import torch,sklearn,scipy
    from network import transform,Fusion
    rows=pd.read_csv(HERE/'simulated_candidates.csv');cases=pd.read_csv(HERE/'simulated_cases.csv')
    with np.load(HERE/'candidate_views.npz',allow_pickle=False) as d:A={k:d[k] for k in d.files}
    tr=rows.split.eq('train').to_numpy()&(rows.label.to_numpy()>=0);va=rows.split.eq('tune').to_numpy()&(rows.label.to_numpy()>=0)
    scaler=StandardScaler().fit(A['scal'][tr]);X=transform(A['spec'],A['phase'],A['track'],A['scal'],scaler.mean_,scaler.scale_)
    Xt=[a[tr] for a in X];Xv=[a[va] for a in X];y=rows.label.to_numpy();report={'training_members':[],'models':{},'splits':cfg['splits']};states={}
    pred=[];started=time.time()
    for k,seed in enumerate(cfg['member_seeds']):
        net,r=train_member(Xt,y[tr],Xv,y[va],seed,cfg['epochs']);pred.append(score_net(net,X));report['training_members'].append(r)
        for n,v in net.state_dict().items():states[f'm{k}__{n}']=v.detach().numpy()
        print('TRAIN_MEMBER',k,r['best_epoch'],round(r['tuning_loss'],4),round(time.time()-started,1),flush=True)
    p=np.mean(pred,axis=0)
    lr=LogisticRegression(C=.3,max_iter=3000).fit(X[3][tr],y[tr]);plr=lr.predict_proba(X[3])[:,1]
    yp=np.random.default_rng(cfg['seed']+999).permutation(y[tr])
    shuffled,rs=train_member(Xt,yp,Xv,y[va],cfg['seed']+999,cfg['epochs']);ps=score_net(shuffled,X)
    report['shuffled_training_member']=rs
    for n,v in shuffled.state_dict().items():states[f'shuffled__{n}']=v.detach().numpy()
    states.update(scaler_mean=scaler.mean_,scaler_scale=scaler.scale_,logistic_coef=lr.coef_,logistic_intercept=lr.intercept_,feature_names=np.array(FEATURES))
    np.savez_compressed(HERE/'weights_safe.npz',**states)
    thresholds={};per_series=[]
    for name,score in [('fusion',p),('logistic',plr),('shuffled_fusion',ps)]:
        mask=rows.split.eq('calibration')&~rows.injected
        z=rows.loc[mask,['case_id']].assign(score=score[mask.to_numpy()]).groupby('case_id').score.max().to_numpy()
        tau=float(np.quantile(z,.95,method='higher'));thresholds[name]=tau
        rr={};
        for split in ['calibration','regression','test']:
            rr[split],cc=metrics(rows,cases,score,tau,split);cc['model']=name;per_series.append(cc)
            if split=='test':rr['test']['group_bootstrap']=boot_group(cc)
        rr['threshold']=tau;rr['calibration_rule']='accept score strictly greater than 95th higher quantile of null-series maxima';report['models'][name]=rr
        rows[f'{name}_score']=score
    report['shuffled_control_pass']=report['models']['shuffled_fusion']['test']['candidate_roc_auc']<=.6
    report['n_train_labelled']=int(tr.sum());report['n_tune_labelled']=int(va.sum());report['n_candidate_rows']=len(rows);report['n_series']=len(cases)
    report['simulation_only']=True;report['status']='DRAFT: corrected v2; unvalidated on real-planet labels';report['runtime_training_seconds']=time.time()-started
    report['test_scope']='Six fresh cadence groups selected before v2 outcomes; original six test groups are retrospective regression only.'
    report['versions']={'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__,'torch':torch.__version__}
    report['provenance']={'protocol_sha256':sha(HERE/'protocol.json'),'code_sha256':sha(__file__),'network_sha256':sha(HERE/'network.py')}
    (HERE/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False));(HERE/'thresholds.json').write_text(json.dumps(thresholds,indent=2))
    rows.to_csv(HERE/'scored_candidates.csv',index=False);pd.concat(per_series,ignore_index=True).to_csv(HERE/'series_metrics.csv',index=False)
    # Independent safe-array reload verifies no pickle checkpoint is needed.
    with np.load(HERE/'weights_safe.npz',allow_pickle=False) as d:
        net=Fusion(20);net.load_state_dict({k[4:]:torch.from_numpy(d[k].copy()) for k in d.files if k.startswith('m0__')})
        check=score_net(net,[a[:32] for a in X]);error=float(np.max(abs(check-pred[0][:32])))
    (HERE/'safe_reload_check.json').write_text(json.dumps({'max_probability_difference':error,'passed':error<1e-7},indent=2));assert error<1e-7
    print(json.dumps({k:{'test':v['test'],'threshold':v['threshold']} for k,v in report['models'].items()},indent=2),flush=True)

def infer(args,cfg):
    import torch
    from network import Fusion,transform
    torch.set_num_threads(2)
    with np.load(HERE/'weights_safe.npz',allow_pickle=False) as d:weights={k:d[k].copy() for k in d.files}
    nets=[]
    for i in range(5):
        n=Fusion(20);prefix=f'm{i}__';n.load_state_dict({k[len(prefix):]:torch.from_numpy(v) for k,v in weights.items() if k.startswith(prefix)});nets.append(n)
    tau=json.loads((HERE/'thresholds.json').read_text())['fusion'];rows=[]
    for target in cfg['inference_only_targets']:
        p=Path(args.cadence_dir)/f'{target}.npz'
        with np.load(p,allow_pickle=False) as z:t,e,era,Z,y=(z[k].copy() for k in ['t','erv','era','Z','rv']);names=z['znames'].tolist();act=z['is_activity'].astype(bool)
        # Inference uses the same deterministic 90-night cap as training.
        ii=np.unique(np.rint(np.linspace(0,len(t)-1,min(90,len(t)))).astype(int));t,e,era,Z,y=t[ii],e[ii],era[ii],Z[ii],y[ii];t=t-t.min()
        ctx=Features(t,e,era,Z,names,act);cands=ctx.evaluate(y)
        arr={k:np.array([c[k] for c in cands]) for k in ['spec','phase','track','scal']}
        X=transform(arr['spec'],arr['phase'],arr['track'],arr['scal'],weights['scaler_mean'],weights['scaler_scale'])
        scores=np.mean([score_net(n,X) for n in nets],axis=0)
        for c,s in zip(cands,scores):rows.append({'target':target,'period_days':c['period'],'amplitude_ms':c['amplitude_ms'],'source':c['source'],'neural_score':float(s),'simulation_threshold':tau,'exceeds_simulation_threshold':bool(s>tau),'nights':len(t),'input_sha256':sha(p),'meaning':'simulation-trained score, not planet probability or discovery significance'})
    (HERE/'real_target_scores.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2),flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('stage',choices=['generate','train','infer','all']);ap.add_argument('--cadence-dir',required=True);ap.add_argument('--work',required=True);ap.add_argument('--workers',type=int,default=2);a=ap.parse_args()
    cfg=json.loads((HERE/'protocol.json').read_text());assert sha(HERE/'protocol.json')==(HERE/'protocol.sha256').read_text().split()[0]
    assert not set(cfg['inference_only_targets'])&{s for v in cfg['splits'].values() for s in v}
    if a.stage in ['generate','all']:generate(a,cfg)
    if a.stage in ['train','all']:train(a,cfg)
    if a.stage in ['infer','all']:infer(a,cfg)
if __name__=='__main__':main()
