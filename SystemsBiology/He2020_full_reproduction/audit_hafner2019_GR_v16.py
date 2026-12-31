"""Post-hoc robustness audit of Hafner v15, no data exclusion from primary or refitting.
Use user-provided TSV locally; only aggregate outputs are written.
"""
import argparse, pathlib, hashlib, json
import pandas as pd
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--data',type=pathlib.Path,required=True);p.add_argument('--forecast',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert h(a.data)=='67de6ffe58906a8284bec48f13736e7f91e019c36c275874c1f0f6d27d1a4d9e'
d=pd.read_csv(a.data,sep='\t');g='Time-dependent GR value'
assert np.isfinite(d[g]).all() and (d[g]>-1).all() and len(d)==3054
d['Replicate']=d.Replicate.astype(str)
cluster=d[(d.CellLine=='MCF7')&(d.Time==96)&(d.Replicate=='3')]
t=d[(d.CellLine=='MCF7')&(d.DrugName=='Palbociclib')].copy()
assert len(t)==139 and not t.duplicated(['Conc','Time','Replicate']).any()
t['ratio']=np.log2(1+t[g])
f=pd.read_csv(a.forecast).query("window=='centered48'").copy();f['ratio_pred']=np.log2(1+f.predicted_GR)
R=[]
def evaluate(x,stat,col,pred,scope,omit='none'):
 s=x.groupby(['Conc','Time'])[col].agg(stat).reset_index()
 q=f.merge(s,left_on=['dose_uM','time_h'],right_on=['Conc','Time'],validate='many_to_one')
 assert len(q)==3*len(s)
 for m,z in q.groupby('model'):
  e=z[pred]-z[col]
  R.append(dict(scope=scope,omitted_replicate=omit,aggregation=stat,scale=col,model=m,n_means=len(z),n_replicate_rows=len(x),rmse=np.sqrt(np.mean(e**2)),mae=np.mean(abs(e)),bias=np.mean(e)))
evaluate(t,'mean',g,'predicted_GR','original_primary_all')
evaluate(t,'median',g,'predicted_GR','posthoc_robust_all')
evaluate(t,'mean','ratio','ratio_pred','posthoc_growth_rate_ratio_all')
u=t[t.Replicate.isin(['2','3','4'])]
keys=u.groupby(['Conc','Time']).Replicate.nunique(); u=u.set_index(['Conc','Time']).loc[keys[keys==3].index].reset_index()
assert len(u)==105
for omit in ['none','2','3','4']:
 evaluate(u if omit=='none' else u[u.Replicate!=omit],'mean',g,'predicted_GR','posthoc_common_grid_leave_one_out',omit)
pd.DataFrame(R).to_csv(a.out/'robustness_metrics.csv',index=False)
summary={'source':'Hafner et al. 2019, 10.1016/j.chembiol.2019.05.005; HMS LINCS, Synapse syn18488097; NIH P50-GM107618 U54 CA225088 U54 HL127365','input_sha256':h(a.data),'forecast_sha256':h(a.forecast),'all_rows':len(d),'all_nonfinite':int((~np.isfinite(d[g])).sum()),'all_GR_below_minus_1':int((d[g]<-1).sum()),'all_GR_gt_2':int((d[g]>2).sum()),'all_GR_gt_5':int((d[g]>5).sum()),'cluster_label':'MCF7 replicate 3, 96h','cluster_rows':len(cluster),'cluster_GR_gt_5':int((cluster[g]>5).sum()),'cluster_drugs':int(cluster.DrugName.nunique()),'unique_MCF7_palbo_dose_time':int(t.groupby(['Conc','Time']).ngroups),'shared_grid_reps_2_3_4':int(u.groupby(['Conc','Time']).ngroups),'raw_control_counts_present':False,'notes':'Thresholds >2 and >5 are descriptive, not rejection thresholds. All observations retained in primary and robust summaries. Leave-one-replicate-out across fixed common grid is influence diagnostic, not a replacement for primary. Raw control counts unavailable in supplied GR tables. Centered 48h window supported by Hafner 2016 method and 2019 48h interval; exact dataset labeling not independently documented. No refitting or exclusion.'}
(a.out/'audit_manifest.json').write_text(json.dumps(summary,indent=2))
print(pd.DataFrame(R).to_string(index=False))
