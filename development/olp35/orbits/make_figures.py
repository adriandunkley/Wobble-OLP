"""Observed-data figures from stored, conditional orbital fits."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).parent
OUT=ROOT/'figures';OUT.mkdir(exist_ok=True)
sns.set_theme(style='whitegrid',font='DejaVu Sans',font_scale=1.05,rc={
    'axes.spines.top':False,'axes.spines.right':False,'grid.color':'#e4e7eb',
    'grid.linewidth':.6,'axes.labelcolor':'#202b33','text.color':'#202b33'})
result=json.loads((ROOT/'results/orbit_results.json').read_text())
cases={c['label']:c for c in result['cases']}

selected=[('original_olp34_GLS','circular_local_search','Original RVs, no activity terms'),
          ('original_olp34_LIN','circular_local_search','Original activity preparation'),
          ('rebuilt_no_rv_clipping_LIN','circular_local_search','Rebuilt activity preparation'),
          ('rebuilt_no_rv_clipping_LIN','eccentric_cap_0.8','Rebuilt, eccentric orbit'),
          ('rebuilt_no_rv_clipping_pre_upgrade_LIN','circular_local_search','Pre-upgrade nights only')]
rows=[]
for case,model,label in selected:
    m=next(m for m in cases[case]['models'] if m['model']==model)
    rows.append({'fit':label,'period_days':m['period_days'],'amplitude_ms':m['semiamplitude_ms'],
                 'eccentricity':m['eccentricity'],'nights':cases[case]['nights']})
df=pd.DataFrame(rows);df.to_csv(OUT/'GJ798_model_sensitivity.csv',index=False)
fig,(ax,bx)=plt.subplots(1,2,figsize=(12.5,5.4),gridspec_kw={'width_ratios':[1.35,1]},sharey=True)
fig.subplots_adjust(top=.73,bottom=.23,left=.285,right=.965,wspace=.24)
y=np.arange(len(df));col=['#555f67','#246b91','#246b91','#bc5b2c','#a77e19']
for i,r in df.iterrows():
    ax.scatter(r.period_days,i,c=col[i],s=65,zorder=3)
    ax.text(r.period_days+.07,i+.13,f'{r.period_days:.3f}',fontsize=10,color=col[i])
    bx.scatter(r.amplitude_ms,i,c=col[i],s=65,zorder=3)
    bx.text(r.amplitude_ms+.045,i+.13,f'{r.amplitude_ms:.2f}',fontsize=10,color=col[i])
ax.set_yticks(y,df.fit);ax.invert_yaxis();ax.set_xlim(26.35,30.6);bx.set_xlim(0,2.3)
ax.set_xlabel('Best fitted period (days)');bx.set_xlabel('RV semiamplitude (m/s)')
for a in [ax,bx]:a.grid(axis='y',visible=False);a.tick_params(axis='y',length=0)
ax.axvline(27.131893,color='#9ca5ad',lw=1,ls='--',zorder=0)
fig.text(.04,.93,'GJ798’s fitted orbit depends on the model',fontsize=21,weight='bold')
fig.text(.04,.855,'Adrian Dunkley | Wobble-OLP 3.5 | Observed HARPS data, retrospective fits',fontsize=11,color='#56616b')
fig.text(.04,.11,'The search is restricted to 24–30 days around a previously selected signal. These fits do not confirm a planet.',fontsize=10.5)
fig.text(.04,.065,'Source: archived HARPS RVBank measurements; orbit_model_comparison.csv. Points are fitted values, not independent detections.',fontsize=9,color='#626d76')
fig.text(.04,.025,'adriandunkley.net',fontsize=8,color='#7f8991')
for ext in ['png','svg','pdf']:fig.savefig(OUT/f'GJ798_model_sensitivity.{ext}',dpi=180,facecolor='white')
plt.close(fig)

case=cases['rebuilt_no_rv_clipping_LIN'];s=case['series'];m=next(m for m in case['models'] if m['model']=='circular_fixed_27.131893d')
t=np.array(s['bjd'])-case['reference_bjd'];phase=(t/27.131893)%1
curvephase=np.linspace(0,1,500);b=np.array(m['linear_coefficients'][-2:]);curve=np.cos(2*np.pi*curvephase)*b[0]+np.sin(2*np.pi*curvephase)*b[1]
fig,ax=plt.subplots(figsize=(10.5,6));fig.subplots_adjust(top=.75,bottom=.23,left=.105,right=.96)
ax.errorbar(phase,s['nuisance_adjusted_rv_ms'],yerr=s['err_ms'],fmt='o',ms=4.5,color='#246b91',ecolor='#b4c6d1',alpha=.85,lw=.8)
ax.plot(curvephase,curve,color='#bc5b2c',lw=2,label='Conditional circular fit')
ax.axhline(0,color='#8e969c',lw=.7);ax.set_xlabel('Orbital phase at the previously selected 27.131893-day period');ax.set_ylabel('Activity-adjusted radial velocity (m/s)');ax.set_xlim(0,1)
fig.text(.06,.93,'A 27-day sinusoid can fit the GJ798 residuals',fontsize=20,weight='bold')
fig.text(.06,.855,'Adrian Dunkley | Wobble-OLP 3.5 | 65 observed HARPS nights',fontsize=11,color='#56616b')
fig.text(.06,.13,'The activity model and orbit use the same observations. A visible phase curve is not independent confirmation.',fontsize=10.5)
fig.text(.06,.08,'Error bars: formal measurement uncertainty only. Fitted additional jitter: '+f"{m['jitter_ms']:.2f} m/s. Source: orbit_results.json.",fontsize=9.5,color='#626d76')
fig.text(.06,.035,'adriandunkley.net',fontsize=8,color='#7f8991')
for ext in ['png','svg','pdf']:fig.savefig(OUT/f'GJ798_conditional_phase.{ext}',dpi=180,facecolor='white')
plt.close(fig)
(OUT/'figure_notes.md').write_text('''# Figure notes\n\nThese are observed-data, post-selection figures. The sensitivity figure compares fits to largely identical HARPS measurements. It uses points, not uncertainty intervals. The phase plot subtracts jointly fitted nuisance terms and folds at the old full-data-selected period; it is descriptive. Error bars show formal errors and omit fitted jitter. Figure inputs are stored in the CSV and orbital JSON.\n\nAlternative text: the preferred local circular period is 26.700 days without activity indicators, about27.125–27.127 days with activity indicators, and29.942 days on pre-upgrade nights alone. The full-series fitted amplitude is around1.5–1.9 m/s across the displayed fits.\n''')
