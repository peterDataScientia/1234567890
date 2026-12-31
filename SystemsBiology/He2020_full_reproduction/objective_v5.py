from pathlib import Path
import pandas as pd,numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
b=Path('SystemsBiology/He2020_full_reproduction/results')
e=b/'original_cohort_v3';n=b/'figure_audit_v2/normalization';o=b/'objective_v5';o.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(b/'calibration/calibration_partition.csv');d=d[(d.partition=='calibration')&(d.time_h>0)&(d.sd>0)].copy();assert len(d)==84
p=pd.read_csv(n/'protein_normalization_candidates.csv')
p=p[((p.condition.str.contains('palbo'))&(p.normalization=='actin'))|(~p.condition.str.contains('palbo')&(p.normalization=='mean_actin_tubulin'))]
p=p.rename(columns={'protein':'observable','script_time_h':'time_h','mean':'raw_mean','sd':'raw_sd'})
c=pd.read_csv(n/'cell_normalization.csv').rename(columns={'mean':'raw_mean','sd':'raw_sd'});c['observable']='cell';c['workbook_time_h']=c.time_h
raw=pd.concat([p,c],ignore_index=True)
d=d.merge(raw[['condition','observable','time_h','workbook_time_h','raw_mean','raw_sd']],on=['condition','observable','time_h'],validate='one_to_one');assert len(d)==84
d.to_csv(o/'training_rows.csv',index=False)
a=[]
for f in sorted(e.glob('uncertainty_*.mat')):
 for k,v in loadmat(f).items():
  if isinstance(v,np.ndarray) and v.ndim==4 and v.shape[:3]==(7,9,6):a.append(v)
a=np.concatenate(a,axis=3);assert a.shape==(7,9,6,400)
cases=['E2','E2dep','E2ICI500nM','E2palbo1uM','E2depICI500nM','E2deppalbo1uM'];obs=['cMyc','cyclinD1_total','ER_total','p21_total','ppRb','Rb_total','cell'];times=[0,4,24,48,72,96,120,144,168]
out=[];detail=[]
for label,tc,mc,sc in [('deposited_day5','time_h','observed','sd'),('deposited_day6','workbook_time_h','observed','sd'),('raw_day5','time_h','raw_mean','raw_sd'),('raw_day6','workbook_time_h','raw_mean','raw_sd')]:
 y=np.stack([a[obs.index(r.observable),times.index(getattr(r,tc)),cases.index(r.condition)] for r in d.itertuples()])
 z=((y-d[mc].to_numpy()[:,None])/d[sc].to_numpy()[:,None])**2
 assert np.isfinite(z).all()
 for j,cost in enumerate(z.sum(axis=0),1):out.append(dict(convention=label,set=j,cost=cost))
 for j,r in enumerate(d.itertuples()):detail.append(dict(convention=label,condition=r.condition,observable=r.observable,time_h=getattr(r,tc),mean_cost=z[j].mean(),max_cost=z[j].max()))
s=pd.DataFrame(out);s.to_csv(o/'costs.csv',index=False);pd.DataFrame(detail).to_csv(o/'row_contributions.csv',index=False)
q=s.groupby('convention').cost.agg(['min','median','max']).reset_index();q.to_csv(o/'summary.csv',index=False)
old=pd.read_csv(e/'original_costs.csv').calibration_cost.to_numpy();new=s[s.convention=='deposited_day5'].cost.to_numpy();print('baseline max difference',np.max(abs(old-new)))
f,ax=plt.subplots()
for k,g in s.groupby('convention'):ax.hist(g.cost,bins=np.arange(0,max(s.cost)+20,20),histtype='step',label=k)
ax.set(xlabel='SD weighted SSE',ylabel='Count');ax.legend();f.savefig(o/'cost_histograms.png',dpi=150)
(o/'REPORT.md').write_text('Four predeclared training-only diagnostics: deposited versus raw replicate mean/SD and script day5 versus workbook day6. No refitting or holdout selection. Published Eq 2.7 uses SD of three replicates. Figure S3 approximate support is not an optimization target. Saved ensemble grid used; baseline discrepancy from direct integration is reported.\n')
print(q.to_string(index=False))
