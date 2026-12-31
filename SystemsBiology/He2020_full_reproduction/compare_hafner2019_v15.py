"""Evaluate saved frozen forecasts against authorized local TSVs, without fitting.
Usage: python compare_hafner2019_v15.py --data /path/to/two/TSVs --forecast /path/to/frozen_GR_predictions.csv --out /path/to/report
"""
import argparse, pathlib, hashlib, json
import numpy as np
import pandas as pd
p=argparse.ArgumentParser()
p.add_argument('--data',type=pathlib.Path,required=True);p.add_argument('--forecast',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
hashes={'TableS6_TimeDepGRvalues.tsv':'67de6ffe58906a8284bec48f13736e7f91e019c36c275874c1f0f6d27d1a4d9e','TableS6_GRvalues_panel.tsv':'99033569a79b57e42aeeec743c9020bd7f88e44d6b7480a28e45723ca26dcc17'}
for n,h in hashes.items():assert hashlib.sha256((a.data/n).read_bytes()).hexdigest()==h
t=pd.read_csv(a.data/'TableS6_TimeDepGRvalues.tsv',sep='\t');d=pd.read_csv(a.data/'TableS6_GRvalues_panel.tsv',sep='\t')
t=t[(t.CellLine=='MCF7')&(t.DrugName=='Palbociclib')].rename(columns={'Conc':'dose_uM','Time':'time_h','Time-dependent GR value':'observed_GR','Replicate':'replicate'})
d=d[(d['Cell line']=='MCF7')&(d.Drug=='Palbociclib')].rename(columns={'Concenetration (uM)':'dose_uM','Time (h)':'time_h','GR value':'observed_GR'})
assert len(t)==139 and len(d)==9 and not t.duplicated(['dose_uM','time_h','replicate']).any()
f=pd.read_csv(a.forecast)
for v in [t,d,f]:v['dose_key']=v.dose_uM.round(9)
assert f.model.nunique()==3 and not f.duplicated(['model','dose_key','time_h','window']).any()
metrics=[]
def compare(dataset,obs,window):
    s=obs.groupby(['dose_key','time_h'],as_index=False).observed_GR.agg(n='count',observed='mean')
    q=f[f.window==window].merge(s,on=['dose_key','time_h'],validate='many_to_one')
    assert len(q)==3*len(s)
    for model,g in q.groupby('model'):
        for scope,z in [('all',g),*[(f'dose_{k:g}',v) for k,v in g.groupby('dose_key')]]:
            err=z.predicted_GR-z.observed
            metrics.append(dict(dataset=dataset,window=window,model=model,scope=scope,n_means=len(z),n_observations=int(z.n.sum()),rmse=float(np.sqrt(np.mean(err**2))),mae=float(np.mean(abs(err))),bias=float(np.mean(err))))
    return q
q1=compare('time_dependent',t,'centered48')
q2=compare('time_dependent_common_subset',t[t.time_h>=48],'centered48')
q3=compare('time_dependent_common_subset',t[t.time_h>=48],'trailing48')
q4=compare('dose_response_panel',d,'endpoint72')
pd.DataFrame(metrics).to_csv(a.out/'metrics.csv',index=False)
# Source observations not redistributed; only aggregate performance and audit counts.
summary={'source':'Hafner et al. 2019 doi:10.1016/j.chembiol.2019.05.005; HMS LINCS/Synapse syn18488097, syn18488094; NIH P50-GM107618 U54 CA225088 U54 HL127365','input_sha256':hashes,'predictions_sha256':hashlib.sha256(a.forecast.read_bytes()).hexdigest(),'time_dependent_MCF7_palbo_rows':len(t),'panel_MCF7_palbo_rows':len(d),'time_dependent_unique_dose_time':len(t.groupby(['dose_key','time_h'])),'replicate_ids':sorted(map(int,t.replicate.unique())),'primary_dose':3.1623,'primary_window':'centered48 (time label assumption, earliest time 24h; authors describe 48h intervals but label alignment not confirmed)','sensitivity':'centered vs trailing on same >=48 h rows; do not select the better after seeing results','scope':'GR, not cell-count comparison. Assay/hormone conditions differ. 3.1623 uM exceeds He2020 calibration dose. Means weighted equally, repeated measurements correlated, descriptive only. Original raw files stay local. No fit. No statistical or clinical superiority claims.'}
(a.out/'validation_manifest.json').write_text(json.dumps(summary,indent=2))
print(pd.DataFrame(metrics).query("scope == 'all' or scope == 'dose_3.1623'").to_string(index=False))
