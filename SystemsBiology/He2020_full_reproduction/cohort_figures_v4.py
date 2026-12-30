from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
b=Path('SystemsBiology/He2020_full_reproduction')
e=b/'results/original_cohort_v3'; o=b/'results/cohort_figures_v4';o.mkdir(parents=True,exist_ok=True)
m=b.parent/'He2020_matlab/results'
p=pd.read_csv(m/'protein_comparison.csv').rename(columns={'protein':'observable'})
c=pd.read_csv(m/'cell_comparison.csv');c['observable']='cell'
d=pd.concat([p,c],ignore_index=True)
bands=pd.read_csv(e/'central98_prediction_bands.csv')
d=d.merge(bands,on=['condition','observable','time_h'],validate='one_to_one')
d['holdout']=d.condition.isin(['E2depICI500nM','E2deppalbo1uM'])
d['figure']=np.select([d.holdout & (d.condition=='E2depICI500nM') & (d.observable!='cell'),d.holdout,d.observable=='cell',d.condition=='E2palbo1uM'],['S7','S8','S5','S6'],default='S4')
d['covered']=d.observed_mean.between(d.q01,d.q99)
d['residual']=d['median']-d.observed_mean
d.to_csv(o/'S4_S8_points.csv',index=False)
rows=[]
for fig,g in d.groupby('figure'):
 h=g[g.time_h>0];rows.append(dict(figure=fig,n=len(h),coverage=h.covered.mean(),rmse=np.sqrt(np.mean(h.residual**2))))
 groups=list(g.groupby(['condition','observable']))
 f,axs=plt.subplots(len(groups),1,figsize=(7,2.5*len(groups)),squeeze=False)
 for ax,((case,obs),z) in zip(axs.flat,groups):
  t=bands[(bands.condition==case)&(bands.observable==obs)].sort_values('time_h')
  ax.fill_between(t.time_h/24,t.q01,t.q99,alpha=.25);ax.plot(t.time_h/24,t['median']);ax.errorbar(z.time_h/24,z.observed_mean,yerr=z.observed_sem,fmt='o');ax.set_title(case+' '+obs)
 f.tight_layout();f.savefig(o/(fig+'.png'),dpi=130);plt.close(f)
pd.DataFrame(rows).to_csv(o/'S4_S8_metrics.csv',index=False)
cases=['E2','E2dep','E2ICI500nM','E2palbo1uM','E2depICI500nM','E2deppalbo1uM'];times=[0,4,24,48,72,96,120,144,168]
bm=bands[bands.observable=='cell'].pivot(index='time_h',columns='condition',values='median').reindex(index=times,columns=cases).to_numpy()
a=[]
for f in sorted(e.glob('uncertainty_*.mat')):
 for k,v in loadmat(f).items():
  if isinstance(v,np.ndarray) and v.ndim==4 and v.shape[:3]==(7,9,6):a.append(v)
arr=np.concatenate(a,axis=3);assert arr.shape[-1]==400
err=[np.max(abs(np.median(x,axis=2)-bm)) for x in arr];i=np.argmin(err);assert err[i]<.001
v=arr[i];sy=[]
for label,j,k in [('dep_ici',2,4),('dep_palbo',3,5)]:
 for t in [24,72,144,168]:
  z=v[times.index(t)];A,B,C=1-z[1]/z[0],1-z[j]/z[0],1-z[k]/z[0]
  for metric,s in [('HSA',100*(C-np.maximum(A,B))),('Bliss',100*(C-A-B+A*B))]:
   for n,x in enumerate(s,1):sy.append(dict(condition=label,day=t//24,metric=metric,set=n,score=x))
s=pd.DataFrame(sy);s.to_csv(o/'S9_per_set.csv',index=False)
q=s.groupby(['condition','day','metric']).score.agg(['mean','std','count']).reset_index();q.to_csv(o/'S9_summary.csv',index=False)
ref=pd.read_csv(b/'figure_reference_v2/reference_v2.csv',dtype={'figure':str});q['observable']='sim_'+q.metric
r=ref[ref.figure=='S9'].merge(q,left_on=['condition','index','observable'],right_on=['condition','day','observable']);r['residual']=r['mean']-r.reference;r.to_csv(o/'S9_reference_comparison.csv',index=False)
for metric,g in q.groupby('metric'):
 f,ax=plt.subplots()
 for case,z in g.groupby('condition'):ax.errorbar(z.day,z['mean'],yerr=z['std'],label=case)
 ax.axhline(0,color='gray');ax.legend();ax.set(xlabel='Day',ylabel=metric+' score (%)');f.savefig(o/('S9_'+metric+'.png'));plt.close(f)
cost=pd.read_csv(e/'original_costs.csv').calibration_cost
pd.DataFrame([dict(convention=k,min=(cost*v).min(),median=(cost*v).median(),max=(cost*v).max()) for k,v in [('current_SD_SSE',1),('half_SD_SSE',.5),('SEM_SSE',3),('mean_SD_SSE_84',1/84)]]).to_csv(o/'objective_scaling_diagnostic.csv',index=False)
meta=json.loads((e/'cohort_summary.json').read_text());meta['acceptance_rule']='Replay all 400 deposited vectors without selection or refitting';(o/'corrected_cohort_metadata.json').write_text(json.dumps(meta,indent=2))
(o/'REPORT.md').write_text('Original deposited cohort replay. S4-S8 compare deposited observations against central 98% ensemble bands, not digitized original bands. S9 compares per-set scores against approximate digitized centers. Objective scaling diagnostic is algebraic only, not evidence of author objective. Day5/day6 and five cell-count discrepancies remain unresolved. No holdout tuning.\n')
print(pd.DataFrame(rows));print(q);print(r.groupby('metric').residual.apply(lambda x:np.sqrt(np.mean(x*x))))
