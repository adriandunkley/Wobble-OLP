from pathlib import Path
import csv,json,hashlib,statistics,collections,math
p=Path(__file__).resolve().parent
raw=p/'J_AA_658_A115.tsv'
rows=[]
for line in raw.read_text().splitlines():
    s=line.strip()
    if not s or s.startswith('#') or not s.startswith('245'):
        continue
    a=[v.strip() for v in s.split('\t')]
    if len(a)!=8: raise ValueError(a)
    vals=[float(v) for v in a[:7]]
    if not all(math.isfinite(v) for v in vals): raise ValueError(a)
    if not all(vals[i]>0 for i in (2,4,6)): raise ValueError(a)
    if a[7] not in ('ESP18','ESP19','ESP21'): raise ValueError(a)
    rows.append(a)
assert len(rows)==114
assert len(set(a[0] for a in rows))==114
columns=['bjd','rv_ccf_ms','rv_ccf_err_ms','fwhm_ms','fwhm_err_ms','rv_tm_ms','rv_tm_err_ms','instrument_segment']
output=p/'proxima_espresso_faria2022.csv'
with output.open('w',newline='') as f:
    w=csv.writer(f); w.writerow(columns); w.writerows(rows)
subsets={}
for key in ['ESP18','ESP19','ESP21']:
    selected=[a for a in rows if a[7]==key]
    times=[float(a[0]) for a in selected]
    subsets[key]={'n_rows':len(selected),'first_bjd':min(times),'last_bjd':max(times), 'median_ccf_error_ms':statistics.median(float(a[2]) for a in selected),'median_tm_error_ms':statistics.median(float(a[6]) for a in selected)}
times=[float(a[0]) for a in rows]
metadata={
  'target':{'primary_name':'Proxima Centauri','aliases':['GJ 551','Gl 551','HIP 70890','alpha Cen C']},
  'data_status':'RECOVERED_ACTUAL_EPOCH_RV_ROWS',
  'paper':{'title':'A candidate short-period sub-Earth orbiting Proxima Centauri','authors':'Faria et al.','year':2022,'journal':'Astronomy & Astrophysics','volume':658,'article':'A115','doi':'10.1051/0004-6361/202142337','arxiv':'2202.05188','pdf_url':'https://www.eso.org/public/archives/releases/sciencepapers/eso2202/eso2202a.pdf'},
  'catalogue':{'id':'J/A+A/658/A115','table':'table','dataset_doi':'10.26093/cds/vizier.36580115','download_url':'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F658%2FA115&-out.all=&-out.max=2000','download_utc':'2026-12-07T02:49:01','readme_url':'https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/A%2BA/658/A115?format=html&tex=true'},
  'transformation':'Whitespace stripped; columns renamed; all 114 published rows and published decimal precision preserved. No rows clipped, nightly bins formed, velocities shifted, or uncertainties modified.',
  'time':{'column':'bjd','unit':'day','convention_explicit_in_catalogue':'full Barycentric Julian Date (not BJD-2450000)','timescale':'Not explicitly specified as TDB or UTC in downloaded catalogue header or inspected paper; preserve published BJD values.','first_bjd':min(times),'last_bjd':max(times),'baseline_days_from_actual_rows':max(times)-min(times)},
  'column_map':dict(zip(columns,['BJD','RV','e_RV','FWHM','e_FWHM','RVTM','e_RVTM','Subset'])),
  'column_units':dict(zip(columns,['day','m/s','m/s','m/s','m/s','m/s','m/s','label'])),
  'n_rows':len(rows),'n_unique_bjd':len(set(times)),'subsets':subsets,
  'analysis_notes':[
    'CCF and template-matching RVs are alternative reductions of the same spectra. They must not be concatenated or counted as independent observations.',
    'Use separate velocity offsets for ESP18, ESP19, ESP21. The paper reports a June 2019 fibre-link intervention and a later post-COVID calibration-lamp change. ESP18 is a label: those data were observed in 2019.',
    'If modelling FWHM, also allow its segment offsets. Published study jointly models RV and FWHM stellar activity; a simple periodogram is only a positive-control recovery, not a reproduction of the published inference.',
    'The published table already excludes three spectra for instrumental issues; no additional exclusions were applied here.',
    'Suarez Mascareno et al. 2020 includes overlapping ESPRESSO observations. Its ESPRESSO rows must not be appended to the 2022 release as independent data.',
    'The tabulated RV scale is approximately -21 km/s. Instrumental offsets are fitted; do not interpret its absolute zero point as an external absolute RV calibration.',
    'This is an external-instrument positive control for the already-opened known GJ551 target, not independent evidence about GJ798.'
  ],
  'published_instrumental_exclusions_bjd':[2458598.523839,2458695.52992,2459314.583084],
  'files':{}
}
for f in [raw,output,p/'Faria2022.pdf']:
    if not f.exists():
        continue  # The source paper is linked; redistribution is optional.
    metadata['files'][f.name]={'size_bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
(p/'proxima_espresso_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
print(json.dumps({'csv':str(output),'n_rows':len(rows),'first_bjd':min(times),'last_bjd':max(times),'baseline_days':max(times)-min(times),'subsets':subsets,'metadata':str(p/'proxima_espresso_metadata.json')},indent=2))
