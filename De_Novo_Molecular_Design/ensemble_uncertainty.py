import json
from pathlib import Path
import numpy as np
import pandas as pd
import joblib
from sklearn.base import clone
from sklearn.model_selection import GroupKFold
from sklearn.metrics import r2_score
from scipy.stats import spearmanr
from uncertainty import matrix
from applicability_domain import ROOT,TARGETS,canonical,scaffold
out=Path("ensemble_results");out.mkdir(exist_ok=True)
c=pd.read_csv("candidate_input/nine_candidates.csv");assert len(c)==9
C=matrix(c.SMILES.tolist())
preds={};metrics=[];rows=[]
for t in TARGETS:
    d=pd.read_csv(ROOT/"data"/f"{t}_provisional_model_ready.csv")
    h=pd.read_csv(ROOT/"data"/f"{t}_test_predictions.csv")
    tr=d.loc[~d.SMILES.map(canonical).isin(set(h.SMILES.map(canonical)))].reset_index(drop=True)
    g=tr.SMILES.map(canonical).map(scaffold).to_numpy()
    assert not set(g)&set(h.SMILES.map(canonical).map(scaffold))
    X=matrix(tr.SMILES.tolist());y=tr.pIC50.to_numpy()
    H=matrix(h.SMILES.tolist());obs=h.observed.to_numpy()
    model=joblib.load(ROOT/"models"/f"{t}_Model.joblib")
    assert np.allclose(model.predict(H),h.predicted,atol=1e-5,rtol=0)
    hp=[];cp=[]
    for seed in range(2026,2046):
        for a,b in GroupKFold(5,shuffle=True,random_state=seed).split(X,y,g):
            assert not set(g[a])&set(g[b])
            m=clone(model).fit(X[a],y[a])
            hp.append(m.predict(H));cp.append(m.predict(C))
    hp=np.array(hp);cp=np.array(cp);assert hp.shape==(100,len(h))
    preds[t]=cp
    for n in [5,10,20,40,60,80,100]:
        p=hp[:n].mean(0);s=hp[:n].std(0,ddof=1);e=np.abs(obs-p)
        rho=spearmanr(s,e).statistic
        metrics.append(dict(target=t,members=n,n_test=len(h),rmse=float(np.sqrt(np.mean(e**2))),r2=float(r2_score(obs,p)),spearman=float(rho),mean_sd=float(s.mean()),baseline_rmse=float(np.sqrt(np.mean((obs-h.predicted)**2)))))
    pd.DataFrame(dict(SMILES=h.SMILES,observed=obs,mean=hp.mean(0),sd=hp.std(0,ddof=1),abs_error=np.abs(obs-hp.mean(0)))).to_csv(out/f"{t}_test.csv",index=False)
    pd.DataFrame(hp.T).to_csv(out/f"{t}_test_members.csv",index=False)
    pd.DataFrame(cp.T,index=c.ID).to_csv(out/f"{t}_candidate_members.csv")
    for i,id in enumerate(c.ID):
        rows.append(dict(ID=id,target=t,mean=float(cp[:,i].mean()),sd=float(cp[:,i].std(ddof=1)),q05=float(np.quantile(cp[:,i],.05)),q95=float(np.quantile(cp[:,i],.95))))
pd.DataFrame(metrics).to_csv(out/"ensemble_metrics.csv",index=False)
pd.DataFrame(rows).to_csv(out/"candidate_summary.csv",index=False)
# All cross-target member combinations, not paired folds or calibrated probabilities.
joint=[]
for i,id in enumerate(c.ID):
    a,b,z=[preds[t][:,i] for t in TARGETS]
    dual=np.minimum(a[:,None],b[None,:])
    margin=dual[:,:,None]-z[None,None,:]
    hit=(dual[:,:,None]>=6)&(margin>=1)
    means=[v.mean() for v in (a,b,z)]
    joint.append(dict(ID=id,agreement=float(hit.mean()),mean_joint_fold=float(10**(min(means[:2])-means[2])),mean_dual=float(min(means[:2])),mean_selective=bool(min(means[:2])>=6 and min(means[:2])-means[2]>=1)))
pd.DataFrame(joint).to_csv(out/"joint_agreement.csv",index=False)
print("METRICS "+json.dumps(metrics))
print("JOINT "+json.dumps(joint))
