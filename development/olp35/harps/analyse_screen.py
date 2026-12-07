"""Retrospective catalogue annotation and explicitly limited multiplicity adjustment."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd

def near(f,g,T):return abs(f-g)<=max(1/T,.02*g)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def analyse(result,metadata,out):
    run=json.loads(result.read_text());good=[r for r in run['completed']if r['status']=='complete'];bad=[r for r in run['completed']if r['status']!='complete']
    cat=pd.read_csv(metadata/'raw/nea_pscomppars.csv');ref=pd.read_csv(metadata/'refuted_signals.csv',comment='#')
    maps={('round'+(s or '1')):pd.read_csv(metadata/f'crossmatch_nea{s}.csv').set_index('target')for s in ('','2','3')}
    rows=[];eligible=[]
    for st in good:
        name=st['target'];T=st['span'];c=cat[cat.hostname==st['host']].dropna(subset=['pl_orbper']);rr=ref[ref.target==name]
        xm=maps[st['pool']];known_xmatch=name in xm.index;rot=xm.loc[name,'rotp']if known_xmatch else np.nan
        rots=list(rr[rr.kind=='rotation'].period)+([rot]if pd.notna(rot)else[])
        for x in c.itertuples():
            if x.pl_controv_flag==0 and 2<=x.pl_orbper<=T:
                eligible.append(dict(target=name,pool=st['pool'],role=st['role'],historical_kept=st['historical_kept'],planet=x.pl_name,period_days=x.pl_orbper))
        for q in st['rows']:
            P=q['period_days'];f=1/P;labels=[];match=None;archiveP=None
            possible=c[abs(c.pl_orbper-P)/c.pl_orbper<=.02].copy()
            if len(possible):
                possible['relative_error']=abs(possible.pl_orbper-P)/possible.pl_orbper
                x=possible.sort_values(['pl_controv_flag','relative_error']).iloc[0]
                match=x.pl_name;archiveP=float(x.pl_orbper);labels.append('archive'if x.pl_controv_flag==0 else'controversial')
            for x in rr[rr.kind=='refuted'].itertuples():
                if abs(P-x.period)/x.period<=.02:labels.append('refuted')
            for x in c.itertuples():
                g=1/x.pl_orbper
                if abs(P-x.pl_orbper)/x.pl_orbper>.02 and near(f,g,T):labels.append('near_archive_unresolved')
                if any(near(f,h,T)for h in[g*k for k in(2,3,4)]+[abs(g+d)for d in[-1/365.25,1/365.25,-2/365.25,2/365.25,-1,1]]if h>0):labels.append('archive_harmonic_or_alias')
            if any(abs(f-h/p)<=max(1/T,.10*h/p)for p in rots for h in(1,2,3)):labels.append('literature_rotation')
            rp=q['rot_proxy_days']
            if any(abs(f-h/rp)<=max(1/T,.10*h/rp)for h in(1,2,3)):labels.append('indicator_rotation')
            if any(abs(f-h/365.25)<=max(1/T,.04*h/365.25)for h in(1,2,3)):labels.append('annual')
            if P>T/3:labels.append('long_period_low_cycles')
            if q['indicator_relative_power']>=.5:labels.append('indicator_counterpart')
            if not known_xmatch:labels.append('historical_catalogue_crossmatch_unavailable')
            coherence=q['phase_difference_deg']is not None and q['phase_difference_deg']<=45 and q['half_amplitude_ratio']>=.5
            status='archive'if'archive'in labels else'flagged'if labels else'unlabelled'
            adjusted=min(1.,q['p_model']*len(good)*4)
            rows.append(dict(**q,historical_kept=st['historical_kept'],full_nights=st['full_nights'],scan_nights=st['n'],thinned=st['thinned'],host=st['host'],span_days=T,
                labels=';'.join(sorted(set(labels))),status=status,planet_match=match,archive_period_days=archiveP,
                coherent_descriptive=bool(coherence),posthoc_followup=(status=='unlabelled'and q['pass_05']and coherence),
                p_bonferroni_stars_methods=adjusted,pass_bonferroni_05=bool(adjusted<=.05)))
    df=pd.DataFrame(rows);df.to_csv(out/'candidates.csv',index=False);ee=pd.DataFrame(eligible);ee.to_csv(out/'eligible_planets.csv',index=False)
    summary=dict(completed=len(good),failures=bad,full_nights=sum(r['full_nights']for r in good),scan_nights=sum(r['n']for r in good),thinned_stars=sum(r['thinned']for r in good),
        olp_active_fold_counts={str(k):sum(r['n_active_folds']==k for r in good)for k in range(6)},zero_active_olp_fold_targets=[r['target']for r in good if r['n_active_folds']==0],
        catalogue_sha256=digest(metadata/'raw/nea_pscomppars.csv'),family_size_stars_methods=len(good)*4,smallest_possible_model_p=1/60,
        adjusted_p_interpretation='Descriptive Bonferroni arithmetic; model scores are not independently validated real-star false alarm probabilities. Finite Monte Carlo resolution prevents any across-family pass.',groups={})
    for group in ['all','development','previously_opened','historically_kept','historically_rejected']:
        if group in ['all','historically_kept','historically_rejected']:
            m=np.ones(len(df),bool)if group=='all'else df.historical_kept==(group=='historically_kept')
            e=np.ones(len(ee),bool)if group=='all'else ee.historical_kept==(group=='historically_kept')
        else:m=df.role==group;e=ee.role==group
        d=df[m];known=set(ee[e].planet);outgroup={}
        for method in['GLS','LIN','nested','split']:
            a=d[d.method==method];pas=a[a.pass_05];matches=a[(a.status=='archive')&a.planet_match.isin(known)]
            outgroup[method]=dict(stars=a.target.nunique(),eligible_catalogue_planets=len(known),any_period_matches=matches.planet_match.nunique(),
                matched_planets_p05=matches[matches.pass_05].planet_match.nunique(),peaks_p05=len(pas),stars_p05=pas.target.nunique(),
                unlabelled_peaks_p05=int((pas.status=='unlabelled').sum()),posthoc_followup_peaks=int(pas.posthoc_followup.sum()),bonferroni_passes=int(a.pass_bonferroni_05.sum()))
        summary['groups'][group]=outgroup
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    df[df.posthoc_followup].to_csv(out/'posthoc_followup.csv',index=False)
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',type=Path,required=True);p.add_argument('--metadata',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();analyse(a.results,a.metadata,a.out)
