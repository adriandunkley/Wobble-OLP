"""Post-scan catalogue crossmatch; labels are never inputs to the detector."""
import argparse,json,hashlib
from pathlib import Path
import pandas as pd
import numpy as np

def close(f,g,T):return abs(f-g)<=max(1/T,.02*g)
def main():
    a=argparse.ArgumentParser();a.add_argument('data_root',type=Path);a.add_argument('--results',type=Path,default=Path('real_results.json'));args=a.parse_args();root=args.data_root;out=args.results.parent
    run=json.loads(args.results.read_text());cat=pd.read_csv(root/'raw/nea_pscomppars.csv');ref=pd.read_csv(root/'refuted_signals.csv',comment='#');maps={s:pd.read_csv(root/f'crossmatch_nea{s}.csv').set_index('target') for s in ('','2','3')};rows=[];eligible=[]
    for st in run['completed']:
        target=st['target'];T=st['span'];s=st['suffix'];c=cat[cat.hostname==st['host']].dropna(subset=['pl_orbper']);r=ref[ref.target==target];rot=maps[s].loc[target,'rotp'];rots=list(r[r.kind=='rotation'].period)+( [rot] if pd.notna(rot) else [] )
        for x in c.itertuples():
            if x.pl_controv_flag==0 and 2<=x.pl_orbper<=T:eligible.append(dict(target=target,role=st['role'],planet=x.pl_name,period=x.pl_orbper,rv_amplitude=x.pl_rvamp if pd.notna(x.pl_rvamp) else None))
        for q in st['rows']:
            P=q['period_days'];f=1/P;labels=[];match=None;cp=None;rv=None
            # Strict relative-period tolerance; intentionally not a very wide resolution window.
            possible=c[abs(c.pl_orbper-P)/c.pl_orbper<=.02].copy()
            if len(possible):
                possible['err']=abs(possible.pl_orbper-P)/possible.pl_orbper;x=possible.sort_values(['pl_controv_flag','err']).iloc[0];match=x.pl_name;cp=float(x.pl_orbper);rv=float(x.pl_rvamp) if pd.notna(x.pl_rvamp) else None;labels.append('archive' if x.pl_controv_flag==0 else 'controversial')
            for x in r[r.kind=='refuted'].itertuples():
                if abs(P-x.period)/x.period<=.02:labels.append('refuted');match=match or x.label
            for x in c.itertuples():
                g=1/x.pl_orbper
                if abs(P-x.pl_orbper)/x.pl_orbper>.02 and close(f,g,T):labels.append('near_archive_unresolved')
                if any(close(f,h,T) for h in [g*k for k in (2,3,4)]+[abs(g+d) for d in [-1/365.25,1/365.25,-2/365.25,2/365.25,-1,1]] if h>0):labels.append('archive_harmonic_or_alias')
            if any(abs(f-h/p)<=max(1/T,.10*h/p) for p in rots for h in (1,2,3)):labels.append('literature_rotation')
            rp=q['rot_proxy_days']
            if any(abs(f-h/rp)<=max(1/T,.10*h/rp) for h in (1,2,3)):labels.append('indicator_rotation')
            if any(abs(f-h/365.25)<=max(1/T,.04*h/365.25) for h in (1,2,3)):labels.append('annual')
            if P>T/3:labels.append('long_period_low_cycles')
            if q['indicator_relative_power']>=.5:labels.append('indicator_counterpart')
            coherence=q['phase_difference_deg'] is not None and q['phase_difference_deg']<=45 and q['half_amplitude_ratio']>=.5
            status='archive' if 'archive' in labels else 'flagged' if labels else 'unlabelled'
            rows.append(dict(**q,host=st['host'],n=st['n'],span=T,labels=';'.join(sorted(set(labels))),status=status,planet_match=match,archive_period_days=cp,archive_amplitude_ms=rv,period_error_pct=abs(P-cp)/cp*100 if cp else None,coherent=coherence,priority_candidate=(status=='unlabelled' and q['pass_05'] and coherence)))
    df=pd.DataFrame(rows);df.to_csv(out/'candidates.csv',index=False);pd.DataFrame(eligible).to_csv(out/'eligible_planets.csv',index=False)
    summary={'completed':len(run['completed']),'failures':run['failures'],'nights':sum(s['n'] for s in run['completed']),'catalogue_sha256':hashlib.sha256((root/'raw/nea_pscomppars.csv').read_bytes()).hexdigest(),'strata':{}}
    for role in ['stratified','illustrative','all']:
        d=df if role=='all' else df[df.role==role];e=[x for x in eligible if role=='all' or x['role']==role];k=set(x['planet'] for x in e);rr={}
        for method in ['GLS','LIN','nested','split']:
            m=d[d.method==method];passed=m[m.pass_05];known=m[(m.status=='archive')&m.planet_match.isin(k)];confirmed=known[known.pass_05]
            rr[method]=dict(eligible=len(k),any_peak_matches=known.planet_match.nunique(),passed_matches=confirmed.planet_match.nunique(),accepted_peaks=len(passed),accepted_stars=passed.target.nunique(),unlabelled_passed=len(passed[passed.status=='unlabelled']),priority_candidates=int(passed.priority_candidate.sum()))
        summary['strata'][role]=rr
    (out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2));print('\nSPLIT archive matches');print(df[(df.method=='split')&(df.status=='archive')].sort_values(['pass_05','period_error_pct'],ascending=[False,True])[['target','planet_match','period_days','archive_period_days','period_error_pct','amplitude_ms','p_model','labels']].to_string(index=False));print('\nSPLIT unlabelled p<=.05');print(df[(df.method=='split')&(df.status=='unlabelled')&df.pass_05][['target','period_days','amplitude_ms','p_model','phase_difference_deg','half_amplitude_ratio','indicator_relative_power','priority_candidate']].to_string(index=False));print('\nAll priority candidates');print(df[df.priority_candidate][['target','method','period_days','amplitude_ms','p_model','phase_difference_deg','half_amplitude_ratio','indicator_relative_power']].to_string(index=False))
if __name__=='__main__':main()
