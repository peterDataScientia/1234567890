"""Exploratory scaffold-separated calibration; no exchangeability guarantee."""
import json, math
import numpy as np
import pandas as pd
import joblib
from sklearn.base import clone
from sklearn.model_selection import GroupShuffleSplit, GroupKFold
from sklearn.ensemble import RandomForestRegressor
from uncertainty import matrix
from applicability_domain import ROOT, TARGETS, canonical, scaffold, CDKDomain
from pathlib import Path

out=Path("conformal_results");out.mkdir(exist_ok=True)
cand=pd.read_csv("candidate_input/nine_candidates.csv")
assert len(cand)==9
metrics=[];tests=[];candidates=[]
def quantile(s,alpha):
    k=math.ceil((len(s)+1)*(1-alpha))
    return float(np.sort(s)[k-1]) if k<=len(s) else float("inf")
for t in TARGETS:
    d=pd.read_csv(ROOT/"data"/f"{t}_provisional_model_ready.csv")
    h=pd.read_csv(ROOT/"data"/f"{t}_test_predictions.csv")
    d["canonical"]=d.SMILES.map(canonical)
    tr=d.loc[~d.canonical.isin(set(h.SMILES.map(canonical)))].reset_index(drop=True)
    g=tr.canonical.map(scaffold).to_numpy()
    X=matrix(tr.SMILES.tolist());y=tr.pIC50.to_numpy()
    H=matrix(h.SMILES.tolist());C=matrix(cand.SMILES.tolist())
    observed=h.observed.to_numpy()
    frozen=joblib.load(ROOT/"models"/f"{t}_Model.joblib")
    assert np.allclose(frozen.predict(H),h.predicted,atol=1e-5,rtol=0)
    def residuals(X,y,g):
        p=np.full(len(y),np.nan)
        for a,b in GroupKFold(5).split(X,y,g):
            p[b]=clone(frozen).fit(X[a],y[a]).predict(X[b])
        assert np.isfinite(p).all()
        return np.abs(y-p)
    baseline=residuals(X,y,g)
    a,b=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=2026).split(X,y,g))
    assert not set(g[a])&set(g[b])
    assert not set(g)&set(h.SMILES.map(canonical).map(scaffold))
    model=clone(frozen).fit(X[a],y[a])
    error=RandomForestRegressor(n_estimators=200,min_samples_leaf=5,max_features=.5,n_jobs=2,random_state=2026).fit(X[a],residuals(X[a],y[a],g[a]))
    scale=lambda z:np.maximum(error.predict(z),.05)
    cal=np.abs(y[b]-model.predict(X[b]))
    for alpha in [.1,.05]:
        for method in ["global_oof","split","adaptive"]:
            m=frozen if method=="global_oof" else model
            q=float(np.quantile(baseline,1-alpha,method="higher")) if method=="global_oof" else quantile(cal/scale(X[b]) if method=="adaptive" else cal,alpha)
            for kind,z,ids in [("test",H,h.SMILES),("candidate",C,cand.ID)]:
                p=m.predict(z);w=q*(scale(z) if method=="adaptive" else np.ones(len(z)))
                frame=pd.DataFrame(dict(ID=list(ids),target=t,method=method,coverage_level=1-alpha,predicted=p,lower=p-w,upper=p+w))
                if kind=="test":
                    frame["observed"]=observed;frame["covered"]=np.abs(observed-p)<=w
                    metrics.append(dict(target=t,method=method,coverage_level=1-alpha,n_fit=len(y) if method=="global_oof" else len(a),n_cal=0 if method=="global_oof" else len(b),n_test=len(h),coverage=float(frame.covered.mean()),mean_width=float(np.mean(2*w)),rmse=float(np.sqrt(np.mean((observed-p)**2)))))
                    tests.append(frame)
                else:candidates.append(frame)
pd.DataFrame(metrics).to_csv(out/"metrics.csv",index=False)
pd.concat(tests).to_csv(out/"test_intervals.csv",index=False)
c=pd.concat(candidates);c.to_csv(out/"candidate_intervals.csv",index=False)
j=c.pivot(index=["ID","method","coverage_level"],columns="target",values=["predicted","lower","upper"])
j.columns=["_".join(x) for x in j.columns];j=j.reset_index()
j["dual_lower"]=j[["lower_CDK2","lower_CDK4"]].min(axis=1)
j["margin_lower"]=j.dual_lower-j.upper_CDK6
j["fold_lower"]=10**j.margin_lower
j["robust"]= (j.dual_lower>=6)&(j.margin_lower>=1)
j["point_selective"]=(j[["predicted_CDK2","predicted_CDK4"]].min(axis=1)>=6)&(j[["predicted_CDK2","predicted_CDK4"]].min(axis=1)-j.predicted_CDK6>=1)
j.to_csv(out/"joint_candidates.csv",index=False)
print("METRICS "+json.dumps(metrics))
print("JOINT "+j.groupby(["method","coverage_level"])[["robust","point_selective"]].sum().reset_index().to_json(orient="records"))
