from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
b=Path('SystemsBiology/He2020_full_reproduction');o=b/'results/selected_vectors_v7'
ref=pd.read_csv(b/'figure_reference_v2/reference_v2.csv',dtype={'figure':str})
u=pd.read_csv(b/'results/extension_v1/parameter_uncertainty.csv');ids=u[u.variable==1]['index'].tolist();assert len(ids)==44
parts=[]
for name in ['set36','set76']:
 s=pd.read_csv(o/f'sensitivity_{name}.csv');s['index']=s.parameter.map({v:i+1 for i,v in enumerate(ids)})
 h=ref[ref.figure.isin(['7','S2'])].merge(s,on=['observable','condition','index']);h['reproduction']=h.sensitivity.abs();h['method']=name;parts.append(h)
r=pd.read_csv(o/'resistance_trajectories.csv')
for name,g in r.groupby('vector'):
 l=g.melt(id_vars=['regimen','day'],value_vars=['cell','cyclinD1_total','ppRb'],var_name='observable',value_name='reproduction')
 h=ref[ref.figure=='8'].merge(l,left_on=['condition','index','observable'],right_on=['regimen','day','observable']);h['method']=name;parts.append(h)
d=pd.concat(parts,ignore_index=True);d['error']=d.reproduction-d.reference;d.to_csv(o/'pointwise.csv',index=False)
q=d.groupby(['figure','method','observable']).error.agg(n='size',rmse=lambda x:np.sqrt(np.mean(x*x)),mae=lambda x:np.mean(abs(x))).reset_index();q.to_csv(o/'metrics.csv',index=False)
for fig,g in d.groupby('figure'):
 f,ax=plt.subplots()
 for name,z in g.groupby('method'):ax.scatter(z.reference,z.reproduction,s=10,alpha=.5,label=name)
 lo=min(g.reference.min(),g.reproduction.min());hi=max(g.reference.max(),g.reproduction.max());ax.plot([lo,hi],[lo,hi],'k--');ax.legend();ax.set(xlabel='Digitized reference',ylabel='Replay',title='Figure '+fig);f.savefig(o/f'figure_{fig}.png',dpi=150);plt.close(f)
(o/'REPORT.md').write_text('Training-selected sets 36 and 76 replayed with inherited Eq43 and resistance implementation. Digitized references approximate. Resistance schedule starts endocrine in alternating arms; exact author schedule and lowest-cost identity remain unverified. No holdout selection or fitting.\n')
print(q.to_string(index=False))
