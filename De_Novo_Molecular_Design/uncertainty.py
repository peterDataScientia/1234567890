"""Training-only scaffold-grouped residual intervals for frozen baseline SVRs.
Empirical marginal intervals, not guaranteed conformal coverage.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import joblib
from sklearn.base import clone
from sklearn.model_selection import GroupKFold
from applicability_domain import canonical, scaffold, fp, TARGETS, ROOT
from rdkit import DataStructs

def matrix(smiles):
    a=np.zeros((len(smiles),2048),dtype=np.uint8)
    for i,s in enumerate(smiles): DataStructs.ConvertToNumpyArray(fp(s),a[i])
    return a

def main():
    out=ROOT/"uncertainty_outputs";out.mkdir(exist_ok=True)
    report={}
    for t in TARGETS:
        d=pd.read_csv(ROOT/"data"/f"{t}_provisional_model_ready.csv")
        h=pd.read_csv(ROOT/"data"/f"{t}_test_predictions.csv")
        d["canonical"]=d.SMILES.map(canonical)
        held=set(h.SMILES.map(canonical))
        assert held<=set(d.canonical)
        tr=d.loc[~d.canonical.isin(held)].reset_index(drop=True)
        groups=tr.canonical.map(scaffold).to_numpy()
        X=matrix(tr.SMILES.tolist()); y=tr.pIC50.to_numpy()
        model=joblib.load(ROOT/"models"/f"{t}_Model.joblib")
        oof=np.full(len(y),np.nan)
        for a,b in GroupKFold(n_splits=5).split(X,y,groups):
            assert not set(groups[a])&set(groups[b])
            oof[b]=clone(model).fit(X[a],y[a]).predict(X[b])
        assert np.isfinite(oof).all()
        errors=np.abs(y-oof)
        q=float(np.quantile(errors,0.95,method="higher"))
        pred=model.predict(matrix(h.SMILES.tolist()))
        assert np.allclose(pred,h.predicted,atol=1e-5,rtol=0)
        observed=h.observed.to_numpy()
        coverage=float(np.mean(np.abs(observed-pred)<=q))
        report[t]=dict(n_train=len(y),n_test=len(h),folds=5,nominal_coverage=0.95,
                       empirical_half_width=q,oof_rmse=float(np.sqrt(np.mean(errors**2))),
                       test_coverage=coverage,test_mean_width=2*q)
        pd.DataFrame(dict(SMILES=tr.SMILES,scaffold=groups,observed=y,predicted_oof=oof,abs_error=errors)).to_csv(out/f"{t}_oof.csv",index=False)
        pd.DataFrame(dict(SMILES=h.SMILES,observed=observed,predicted=pred,lower=pred-q,upper=pred+q,covered=np.abs(observed-pred)<=q)).to_csv(out/f"{t}_test_intervals.csv",index=False)
    print(json.dumps(report,indent=2))
    (out/"uncertainty_audit.json").write_text(json.dumps(report,indent=2))
    rows=[]
    for path in sorted((ROOT/"ad_outputs").glob("molecules_T*_seed*.csv")):
        d=pd.read_csv(path)
        for t in TARGETS:
            q=report[t]["empirical_half_width"]
            d[t+"_lower"]=d[t+"_pIC50"]-q
            d[t+"_upper"]=d[t+"_pIC50"]+q
        d["dual_lower"]=d[["CDK2_lower","CDK4_lower"]].min(axis=1)
        d["conservative_margin"]=d.dual_lower-d.CDK6_upper
        d["conservative_fold"]=10.0**d.conservative_margin
        hit=(d.dual_lower>=6)&(d.conservative_margin>=1)&d.joint_in_AD
        row=dict(run=path.stem,n=len(d),conservative_dual_selective_hits=int(hit.sum()),
                 conservative_dual_hits_in_AD=int(((d.dual_lower>=6)&d.joint_in_AD).sum()))
        rows.append(row);print(json.dumps(row))
        d.to_csv(out/path.name,index=False)
    assert len(rows)==9
    pd.DataFrame(rows).to_csv(out/"baseline_uncertainty_summary.csv",index=False)
if __name__=="__main__": main()
