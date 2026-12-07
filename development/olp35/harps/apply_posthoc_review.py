"""Attach the documented limited literature review without changing frozen labels."""
import argparse
from pathlib import Path
import pandas as pd

REVIEW={
    'HD26965':(42.36,'published_activity_signal','https://arxiv.org/abs/2404.17494','Burrows et al. (2024) attribute the approximately 42-day signal to stellar activity. The supplied short refuted-signal list omits it.'),
    'HD107148':(77.15,'published_revised_known_planet_period','https://doi.org/10.3847/1538-4365/abe23c','Rosenthal et al. (2021), Appendix A.6, support 77 days; the bundled composite snapshot retains 48.056 days, so frozen 2% matching misses the revision.'),
    'GJ654':(15.35,'previously_published_planet_candidate','https://doi.org/10.1051/0004-6361/202346570','Mignon et al. (2024), section 6.2.7, report a 15.35-day candidate; this screen does not introduce it.'),
    'HD103720':(5.435,'previously_diagnosed_known_orbit_leakage','development/olp34/followup.json','Earlier conditional subtraction of the known 4.5557-day orbit and harmonic reduced this peak from 57.82 to 2.60 m/s. Reappearing raw annotation does not reverse that diagnosis.')
}

def run(source,dest):
    data=pd.read_csv(source);flags=[];sources=[];notes=[]
    for r in data.itertuples():
        flag='unreviewed_followup';url='';note='Needs literature, alias and stellar-companion review and independent data; no survey-wide significance established.'
        known=REVIEW.get(r.target)
        if known and abs(r.period_days-known[0])/known[0]<=.02:
            _,flag,url,note=known
        elif r.amplitude_ms>=1000:
            flag='large_amplitude_companion_classification_needed';url='screen_results.json';note='Semi-amplitude exceeds 1 km/s. Check spectroscopic multiplicity and stellar/substellar companion solutions before planetary interpretation; amplitude alone does not establish a class.'
        flags.append(flag);sources.append(url);notes.append(note)
    data['review_status']=flags;data['review_source']=sources;data['review_note']=notes;data.to_csv(dest,index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);a=p.parse_args();run(a.source,a.destination)
