"""Prespecified frozen-transfer audit, no optimization."""
from pathlib import Path
import hashlib, itertools
import numpy as np
import pandas as pd
from scipy.io import loadmat
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
data=root.parent/'datasets/He2023/Zenodo7792216'
out=root/'results/external_he2023_v12'
out.mkdir(parents=True,exist_ok=True)
files={'cellnum.mat':'3ee0d23b4eac2c82ef9497c891f92e00','protein.mat':'90ca7430f9ef5afd6a290a7e43d64d4e'}
hashes=[]
for name,h in files.items():
    b=(data/name).read_bytes()
    assert hashlib.md5(b).hexdigest()==h
    hashes.append(dict(file=name,md5=h,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),doi='10.5281/zenodo.7792216'))
pd.DataFrame(hashes).to_csv(out/'he2023_provenance.csv',index=False)
d={k:v for k,v in loadmat(data/'cellnum.mat',simplify_cells=True).items() if not k.startswith('_')}
protein={k:v for k,v in loadmat(data/'protein.mat',simplify_cells=True).items() if not k.startswith('_')}
days=[0,1,3,6,7,14,21,28]
reg={'Cellnum_Alter_E210nM_palbo250nM_E2dep':'palbo250_E2dep',
     'Cellnum_Alter_E210nM_palbo500nM_E210nM_ICI500nM':'palbo500_ICI500',
     'Cellnum_Alter_E210nM_palbo750nM_E210nM_ICI500nM':'palbo750_ICI500',
     'Cellnum_Alter_E210nM_palbo750nM_overlap_E210nM_ICI500nM':'palbo750_overlap_ICI500'}
rows=[]; inv=[]
for k,a in d.items():
    if isinstance(a,np.ndarray) and a.ndim==2 and a.shape[1]==8:
        inv.append(dict(variable=k,shape=str(a.shape),status='normalized replicates; audited'))
        for j,day in enumerate(days):
            for i,z in enumerate(a[:,j]):
                rows.append(dict(condition=k,day=day,replicate=i+1,normalized_cell=float(z)))
    else:
        inv.append(dict(variable=k,shape=str(getattr(a,'shape','nested')),status='excluded: separate protocol or endpoint'))
for k,a in protein.items():
    inv.append(dict(variable='protein.mat:'+k,shape=str(getattr(a,'shape','nested')),status='mean/SEM summaries; excluded from cell transfer'))
pd.DataFrame(inv).to_csv(out/'data_inventory.csv',index=False)
r=pd.DataFrame(rows);r.to_csv(out/'replicates_all.csv',index=False)
s=r.groupby(['condition','day'],as_index=False).normalized_cell.agg(n='count',observed='mean',sd='std')
s['sem']=s.sd/np.sqrt(s.n);s.to_csv(out/'summary_all.csv',index=False)
dups=[]
for a,b in itertools.combinations([k for k,v in d.items() if isinstance(v,np.ndarray) and v.ndim==2 and v.shape[1]==8],2):
    for j,day in enumerate(days[1:],1):
        x=d[a][:,j];y=d[b][:,j]
        if len(x)==len(y) and np.isfinite(x).all() and np.array_equal(x,y):
            dups.append(dict(condition_a=a,condition_b=b,day=day,n=len(x)))
pd.DataFrame(dups,columns=['condition_a','condition_b','day','n']).to_csv(out/'within_he2023_exact_duplicates.csv',index=False)
old=pd.read_csv(root/'results/figure_audit_v2/normalization/cell_normalization.csv')
mapping={'Cellnum_E210nM':'E2','Cellnum_E2dep':'E2dep','Cellnum_E210nM_ICI500nM':'E2ICI500nM','Cellnum_E210nM_palbo1uM':'E2palbo1uM'}
ov=[]
for new,prior in mapping.items():
    for _,z in s[(s.condition==new)&s.day.isin([1,3,6,7])&(s.n>0)].iterrows():
        m=old[(old.condition==prior)&(old.time_h==z.day*24)]
        for _,a in m.iterrows():
            ov.append(dict(he2023_condition=new,he2020_condition=prior,day=z.day,he2023_mean=z.observed,he2020_author_mean=a.author_mean,he2020_raw_normalized_mean=a['mean'],difference=z.observed-a.author_mean))
pd.DataFrame(ov).to_csv(out/'cross_study_mean_overlap.csv',index=False)
p=s[s.condition.isin(reg)&(s.day>7)&(s.n>0)].copy()
p['regimen']=p.condition.map(reg)
assert len(p)==8 and p.n.sum()==24, p
p.to_csv(out/'primary_manifest.csv',index=False)
print('PRIMARY: 8 timepoint means, 24 replicate observations; four regimens')
pred=pd.read_csv(out/'predictions_frozen.csv')
assert len(pred)==464
q=pred.merge(p,on=['regimen','day'],validate='many_to_one')
assert len(q)==32
q['error']=q.predicted-q.observed
q.to_csv(out/'primary_predictions.csv',index=False)
records=[]
for mod,g in q.groupby('model'):
    for name,a in [('pooled',g),*g.groupby('regimen')]:
        records.append(dict(model=mod,regimen=name,n_means=len(a),n_replicates=int(a.n.sum()),rmse=np.sqrt(np.mean(a.error**2)),mae=np.mean(abs(a.error)),rmsle=np.sqrt(np.mean((np.log1p(a.predicted)-np.log1p(a.observed))**2))))
metrics=pd.DataFrame(records);metrics.to_csv(out/'metrics.csv',index=False)
print(metrics[metrics.regimen=='pooled'].to_string(index=False))
fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained')
for ax,name in zip(axs.flat,reg.values()):
    for model,g in pred[pred.regimen==name].groupby('model'):
        ax.plot(g.day,g.predicted,label=model)
    a=p[p.regimen==name];ax.errorbar(a.day,a.observed,yerr=a['sem'],fmt='ko',label='He2023 mean ± SEM',capsize=3)
    ax.axvline(7,color='gray',ls=':');ax.set(title=name,xlabel='Day',ylabel='Normalized cell number')
axs[0,0].legend(fontsize=7)
fig.savefig(out/'frozen_transfer.png',dpi=180)
pooled=metrics[metrics.regimen=='pooled']
report="""# He2023 frozen transfer v12
Source: He et al. 2023, DOI 10.1016/j.isci.2023.106714; Zenodo 10.5281/zenodo.7792216 (CC BY 3.0 US).
Experimental observations are deposited normalized cell replicate values, not absolute raw cell counts. Missing values remain missing. Protein summaries lack replicate-level values. Time grid from deposited MATLAB source.
Primary: four alternating protocols, strictly after day 7; eight timepoint means (24 replicate entries). Day 0 baseline and day 7 shared/duplicated values excluded. Ten-week replating series and synergy endpoints excluded. Cross-study mean overlap is descriptive, not proof of independent experimental samples. Same laboratory, no sample IDs: candidate external temporal/protocol validation, not certified independent biological replication. No He2023 outcomes used in simulation or parameter fitting.
Published equation baseline uses logistic growth and resistance extension; deposited baseline has no resistance extension. Reconstructed model uses exponential growth and frozen v11 effective E2 inferred from He2020 figure outputs, not independently measured. E2 deprivation step clock restarts per phase for published transfer, using original equations; the reconstructed E2 level is constant. He2023 media renewal dynamics are not present in He2020; transfer is therefore an approximation. Overlap follows deposited 6+1+7 day code. All models use the same 59-vector and untreated steady state; no re-fitting, no selection of parameters.
Scores are descriptive (correlated repeated observations, small n). No clinical claims.
\n"""
report+=pooled.to_csv(index=False)
(out/'report.md').write_text(report)
