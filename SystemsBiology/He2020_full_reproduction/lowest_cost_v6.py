from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
b=Path('SystemsBiology/He2020_full_reproduction')
e=b/'results/original_cohort_v3'; o=b/'results/lowest_cost_v6';o.mkdir(parents=True,exist_ok=True)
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
cases=['E2','E2dep','E2ICI500nM','E2palbo1uM','E2depICI500nM','E2deppalbo1uM'];times=[0,4,24,48,72,96,120,144,168]
bm=bands[bands.observable=='cell'].pivot(index='time_h',columns='condition',values='median').reindex(index=times,columns=cases).to_numpy()
a=[]
for f in sorted(e.glob('uncertainty_*.mat')):
 for k,v in loadmat(f).items():
  if isinstance(v,np.ndarray) and v.ndim==4 and v.shape[:3]==(7,9,6):a.append(v)
arr=np.concatenate(a,axis=3);assert arr.shape[-1]==400
err=[np.max(abs(np.median(x,axis=2)-bm)) for x in arr];i=np.argmin(err);assert err[i]<.001

cost=pd.read_csv(b/'results/objective_v5/costs.csv')
best=cost.loc[cost.groupby('convention').cost.idxmin()].copy()
best.to_csv(o/'lowest_cost_sets.csv',index=False)
obs=['cMyc','cyclinD1_total','ER_total','p21_total','ppRb','Rb_total','cell']
rows=[];points=[]
for q in best.itertuples():
 for fig,g in d.groupby('figure'):
  groups=list(g.groupby(['condition','observable']))
  f,axs=plt.subplots(len(groups),1,figsize=(7,2.5*len(groups)),squeeze=False)
  for ax,((case,ob),z) in zip(axs.flat,groups):
   t=bands[(bands.condition==case)&(bands.observable==ob)].sort_values('time_h')
   y=arr[obs.index(ob),:,cases.index(case),int(q.set)-1]
   ax.fill_between(t.time_h/24,t.q01,t.q99,alpha=.25)
   ax.plot(np.array(times)/24,y,label='lowest training cost')
   ax.errorbar(z.time_h/24,z.observed_mean,yerr=z.observed_sem,fmt='o')
   ax.set_title(case+' '+ob)
   for r in z.itertuples():
    points.append(dict(convention=q.convention,set=q.set,figure=fig,condition=case,observable=ob,time_h=r.time_h,observed=r.observed_mean,predicted=y[times.index(r.time_h)]))
  f.tight_layout();f.savefig(o/(q.convention+'_'+fig+'.png'),dpi=120);plt.close(f)
p=pd.DataFrame(points);p['residual']=p.predicted-p.observed;p.to_csv(o/'pointwise.csv',index=False)
p=p[p.time_h>0];p.groupby(['convention','figure']).residual.agg(n='size',rmse=lambda x:np.sqrt(np.mean(x*x))).to_csv(o/'metrics.csv')
(o/'REPORT.md').write_text('Lowest cost vector chosen separately by each predeclared training-only objective. No holdout selection. Solid line is selected vector, not median. Grid is discrete; observed data comparison is not direct digitization of published solid lines. Original author vector identity remains unverified.\n')
print(best.to_string(index=False))
