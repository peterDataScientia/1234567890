"""Compare immutable extension_v1 and raw normalization against He2020 figures.
No optimization or holdout selection. Reference pixels are approximations."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import hashlib,json
base=Path('SystemsBiology/He2020_full_reproduction')
ext=base/'results/extension_v1';out=base/'results/figure_audit_v2';norm=out/'normalization'
ref=pd.read_csv(base/'figure_reference_v2/reference_v2.csv',dtype={'figure':str})
unc=pd.read_csv(ext/'parameter_uncertainty.csv');var=unc[unc.variable==1].copy();assert len(var)==44
var['index_order']=np.arange(1,45)
normal=pd.read_csv(norm/'protein_normalization_candidates.csv')
reps=pd.read_csv(norm/'normalized_replicates.csv',dtype={'replicate':str})
# Aggregate biological replicates; compare old and corrected means/SEM, not technical pseudoreplication.
p=reps[reps.protein!='cell'].groupby(['condition','protein','normalization','workbook_time_h']).normalized.agg(['mean','std','count']).reset_index()
assert (p['count']==3).all()
p['sem']=p['std']/np.sqrt(p['count'])
m=p.merge(normal[['condition','protein','workbook_time_h','normalization','author_mean','author_sem','script_time_h']],on=['condition','protein','workbook_time_h'],suffixes=('','_author'))
m=m[m.normalization.str.removesuffix('_uncapped')==m.normalization_author].copy()
m['mean_residual']=m['mean']-m.author_mean;m['sem_residual']=m['sem']-m.author_sem
m.to_csv(out/'normalization_aggregation_audit.csv',index=False)
def metrics(g):
    err=g.difference.to_numpy()
    return dict(n=len(g),bias=float(np.mean(err)),mae=float(np.mean(abs(err))),rmse=float(np.sqrt(np.mean(err**2))),pearson=float(g.reference.corr(g.reproduction)) if len(g)>2 and g.reference.std()>0 and g.reproduction.std()>0 else None)
stats=[]
for name,g in m[m.workbook_time_h>0].groupby('normalization'):
    stats.append(dict(normalization=name,n=len(g),mean_rmse=np.sqrt(np.mean(g.mean_residual**2)),sem_rmse=np.sqrt(np.mean(g.sem_residual**2)),matched_means_0p001=(g.mean_residual.abs()<=.001).sum()))
pd.DataFrame(stats).to_csv(out/'normalization_scores.csv',index=False)
lc=pd.read_csv(norm/'loading_controls_raw.csv')
load=[]
for (case,t),g in lc.groupby(['condition','time_h']):
    for col in ['treat_actin','control_actin','treat_tubulin','control_tubulin']:
        x=g[col].dropna();load.append(dict(condition=case,time_h=t,loading_control=col,n=len(x),mean=x.mean(),sd=x.std(),cv=x.std()/x.mean() if len(x)>1 and x.mean()!=0 else np.nan,nonpositive=int((x<=0).sum())))
pd.DataFrame(load).to_csv(out/'loading_control_summary.csv',index=False)
# Sensitivity: compare unsigned plotted values with absolute signed Eq43, no refitting.
comparisons=[]
for file in ['sensitivity_published_nominal.csv','sensitivity_checkpoint_pilot.csv']:
    s=pd.read_csv(ext/file).merge(var[['index','index_order']],left_on='parameter',right_on='index')
    h=ref[ref.figure.isin(['7','S2'])].merge(s,left_on=['observable','condition','index'],right_on=['observable','condition','index_order'],suffixes=('','_param'))
    h['reproduction']=h.sensitivity.abs();h['method']=file.removesuffix('.csv');comparisons.append(h[['figure','observable','condition','index','reference','approx_resolution','series','reproduction','method']])
rr=pd.read_csv(ext/'resistance_trajectories.csv')
for vector,g in rr.groupby('vector'):
    long=g.melt(id_vars=['regimen','day'],value_vars=['cell','cyclinD1_total','ppRb'],var_name='observable',value_name='reproduction')
    h=ref[ref.figure=='8'].merge(long,left_on=['condition','index','observable'],right_on=['regimen','day','observable']);h['method']=vector
    comparisons.append(h[['figure','observable','condition','index','reference','approx_resolution','series','reproduction','method']])
for col in ['reconstructed_cv','published_cv']:
    h=ref[(ref.figure=='S3')&(ref.observable=='CV_percent')].merge(var,left_on='index',right_on='index_order',suffixes=('','_param'))
    h['reproduction']=100*h[col];h['method']=col;comparisons.append(h[['figure','observable','condition','index','reference','approx_resolution','series','reproduction','method']])
cv=var[['index','index_order','reconstructed_cv','published_cv']].copy();cv['delta_cv_percentage_points']=100*(cv.reconstructed_cv-cv.published_cv);cv.to_csv(out/'S3_deposited_vs_reconstructed_CV.csv',index=False)
cohort=pd.read_csv(ext/'frozen_cohort.csv')
cost=cohort.calibration_cost;pd.DataFrame([dict(n=len(cost),minimum=cost.min(),median=cost.median(),maximum=cost.max(),published_minimum_approx=167,published_maximum_approx=300)]).to_csv(out/'S3_cost_support.csv',index=False)
# S9: percentage inhibition relative to matched E2 control; Bliss uses fraction arithmetic.
cases=['E2','E2dep','E2ICI500nM','E2palbo1uM','E2depICI500nM','E2deppalbo1uM']
times=[0,4,24,48,72,96,120,144,168]
sy=[]
def scores(a,b,c,u):
    assert np.all(u>0)
    ia,ib,ic=1-a/u,1-b/u,1-c/u
    return 100*(ic-np.maximum(ia,ib)),100*(ic-(ia+ib-ia*ib))
def emit(v,source,tlist):
    # v: time x condition x biological replicate/parameter set
    for label,b,c in [('dep_ici',2,4),('dep_palbo',3,5)]:
        for i,t in enumerate(tlist):
            if t not in [24,72,144,168]:continue
            for metric,arr in zip(['HSA','Bliss'],scores(v[i,1],v[i,b],v[i,c],v[i,0])):
                for j,value in enumerate(np.atleast_1d(arr),1):
                    sy.append(dict(source=source,condition=label,day=t//24,metric=metric,replicate_or_set=j,score=value))
raw=reps[reps.protein=='cell'].copy();raw['bio']=raw.replicate.str.split('.').str[0]
agg=raw.groupby(['workbook_time_h','condition','bio']).normalized.mean().unstack(['condition','bio'])
cols=pd.MultiIndex.from_product([cases,['1','2','3']]);v=agg.reindex(columns=cols).to_numpy().reshape(-1,6,3);assert np.isfinite(v).all()
emit(v,'raw_biological_replicates',list(agg.index))
cell=pd.read_csv(base.parent/'He2020_matlab/results/cell_comparison.csv')
for col in ['observed_mean','matlab_simulated']:
    a=cell.pivot(index='time_h',columns='condition',values=col).reindex(columns=cases);emit(a.to_numpy()[:,:,None],col,list(a.index))
# Find saved per-set arrays with exact layout, verify cell median against extension bands.
bands=pd.read_csv(ext/'central98_prediction_bands.csv');bm=bands[bands.observable=='cell'].pivot(index='time_h',columns='condition',values='median').reindex(index=times,columns=cases)
arrays=[];mat_audit=[]
for f in sorted(ext.rglob('*.mat')):
    try:
        for k,a in loadmat(f).items():
            if isinstance(a,np.ndarray) and a.ndim==4 and a.shape[:3]==(7,9,6):
                arrays.append((str(f),k,a));mat_audit.append(dict(file=str(f),key=k,shape=str(a.shape)))
    except Exception as ex:mat_audit.append(dict(file=str(f),key='error',shape=str(ex)))
pd.DataFrame(mat_audit,columns=['file','key','shape']).to_csv(out/'S9_mat_inventory.csv',index=False)
cohort_status='No exact per-set trajectories located; nominal and median proxy only.'
if arrays:
    arr=np.concatenate([a for f,k,a in arrays],axis=3)
    # Identify cell observable only if it agrees with saved ensemble median.
    errors=[np.nanmax(abs(np.median(arr[i],axis=2)-bm.to_numpy())) for i in range(7)]
    best=int(np.argmin(errors))
    if arr.shape[-1]==len(cohort) and errors[best]<1e-3:
        emit(arr[best],'extension_cohort_per_set',times);cohort_status=f'{arr.shape[-1]} trajectories verified against cell median (max error {errors[best]:.6g}).'
    else:cohort_status=f'Candidate arrays not validated: {arr.shape}; best median error {errors[best]:.6g}. No cohort synergy claim.'
emit(bm.to_numpy()[:,:,None],'extension_median_proxy',times)
syz=pd.DataFrame(sy);syz.to_csv(out/'S9_scores_by_replicate_or_set.csv',index=False)
summ=syz.groupby(['source','condition','day','metric']).score.agg(['mean','std','count']).reset_index();summ.to_csv(out/'S9_summary.csv',index=False)
for source,g in summ.groupby('source'):
    g=g.copy();g['observable']=('exp_' if source in ['raw_biological_replicates','observed_mean'] else 'sim_')+g.metric
    h=ref[ref.figure=='S9'].merge(g,left_on=['observable','condition','index'],right_on=['observable','condition','day']);h['reproduction']=h['mean'];h['method']=source
    comparisons.append(h[['figure','observable','condition','index','reference','approx_resolution','series','reproduction','method']])
allc=pd.concat(comparisons,ignore_index=True);allc['difference']=allc.reproduction-allc.reference;allc['within_approx_resolution']=allc.difference.abs()<=allc.approx_resolution
allc.to_csv(out/'figure_pointwise_comparison.csv',index=False)
stats=[]
for (fig,method,obs),g in allc.groupby(['figure','method','observable']):
    stats.append(dict(figure=fig,method=method,observable=obs,**metrics(g),fraction_within_approx_resolution=g.within_approx_resolution.mean()))
pd.DataFrame(stats).to_csv(out/'figure_metrics.csv',index=False)
for fig,g in allc.groupby('figure'):
    figobj,ax=plt.subplots(figsize=(7,5))
    for name,gg in g.groupby('method'):ax.scatter(gg.reference,gg.reproduction,s=10,alpha=.5,label=name)
    lo=min(g.reference.min(),g.reproduction.min());hi=max(g.reference.max(),g.reproduction.max());ax.plot([lo,hi],[lo,hi],'k--',lw=1)
    ax.set(xlabel='Published figure (digitized approximation)',ylabel='Reproduction',title='He2020 Figure '+fig);ax.legend(fontsize=7);figobj.tight_layout();figobj.savefig(out/f'Figure_{fig}_comparison.png',dpi=150);plt.close(figobj)
report=f"""# He2020 figure audit v2

Source DOI 10.1098/rsif.2020.0339. Uploaded main SHA256 58449bf088732ec682e04f96ce764bab3d0ee80b5b03d2b3a5a6d2a6fba8ee4e; supplement SHA256 26a85ea94489b1d4f02cff8c100c9525b52d6d86f513ce9fab1cef1e961838aa. Supplement lines 192–208 explicitly cap E2 control normalization at day 3 for subsequent timepoints. Loading-control methods compared separately; actin-only palbo workbook block cannot support tubulin. Biological means/SD use n=3; technical cell readings are averaged within replicate. Workbook day 6 versus MATLAB day 5 alignment by ordinal only; no calibration changes.

Figures 7/S2 compare absolute values of signed sensitivities from Eq43 (44 variable parameters; only plotted conditions). Reference values are approximate pixel extraction, including imperfect grid and colorbar quantization; not original tabulated values. Fig8 uses discrete points sampled from axes and approximate manual alternating points; clipped continuous cell curves not extrapolated. Original figure uses lowest-cost author's set; nominal and pilot are not guaranteed to be that set. Main panel b/c repeated continuous curves partly overlap other traces. Fig S3 CV compared with both deposited and reconstructed coefficients; cost support comparison only, different objective/acceptance definitions preclude exact histogram recreation. Fig S9 uses matched E2 control, HSA max single inhibition and Bliss fraction arithmetic; no clinical inference. Deposited mean-based calculation and median proxy are NOT replicate/cohort means. {cohort_status}

## Quantitative status
Point comparisons: {len(allc)}; reconstructed sets: {len(cohort)}. See figure_metrics.csv, normalization_scores.csv, S9_summary.csv and the pointwise CSV. No thresholds optimized on holdouts; outputs are audit, not declaration of exact reproduction.
"""
(out/'DISCREPANCY_REPORT.md').write_text(report)
print(report)
print(pd.read_csv(out/'normalization_scores.csv').to_string(index=False))
print(pd.read_csv(out/'figure_metrics.csv').to_string(index=False))
print(summ.to_string(index=False))
