"""Continuous multi-objective reward for CDK design; no toxicity claims."""
import json
import numpy as np
import pandas as pd
from pathlib import Path
ROOT=Path(__file__).resolve().parent
WEIGHTS={"potency":0.25,"selectivity":0.30,"domain":0.15,"qed":0.10,"sa":0.08,"properties":0.05,"alerts":0.04,"novelty":0.03}
def sigmoid(x): return 1/(1+np.exp(-np.clip(x,-60,60)))
def score(d):
    d=d.copy()
    # Smooth objectives avoid sparse rewards; dual minimum prevents single-target dominance.
    d["r_potency"]=sigmoid(2*(d[["CDK2_pIC50","CDK4_pIC50"]].min(axis=1)-6))
    d["r_selectivity"]=sigmoid(2*(d[["CDK2_pIC50","CDK4_pIC50"]].min(axis=1)-d.CDK6_pIC50-1))
    d["r_domain"]=d[["CDK2_similarity","CDK4_similarity","CDK6_similarity"]].min(axis=1).clip(0,1)
    d["r_qed"]=d.QED.clip(0,1)
    d["r_sa"]=((10-d.SA_score)/9).clip(0,1)
    d["r_properties"]=d.property_pass.astype(float)
    d["r_alerts"]=np.exp(-0.5*(d.PAINS_count+d.BRENK_count))
    d["r_novelty"]=d.novel_train.astype(float)
    d["reward"]=sum(w*d["r_"+k] for k,w in WEIGHTS.items())
    assert np.isfinite(d.reward).all() and d.reward.between(0,1).all()
    return d
def main():
    out=ROOT/"reward_outputs";out.mkdir(exist_ok=True)
    rows=[];frames=[]
    assert abs(sum(WEIGHTS.values())-1)<1e-10
    for path in sorted((ROOT/"property_outputs").glob("molecules_T*_seed*.csv")):
        d=score(pd.read_csv(path))
        d["run"]=path.stem
        frames.append(d)
        row=dict(run=path.stem,n=len(d),mean_reward=float(d.reward.mean()),max_reward=float(d.reward.max()),median_reward=float(d.reward.median()))
        rows.append(row);print(json.dumps(row),flush=True)
        d.sort_values("reward",ascending=False).to_csv(out/path.name,index=False)
    assert len(rows)==9
    all_d=pd.concat(frames,ignore_index=True)
    # Verify monotonic response holding other objectives fixed.
    sample=all_d.iloc[:1].copy()
    base=score(sample).reward.iloc[0]
    improved=sample.copy();improved["CDK2_pIC50"]+=1;improved["CDK4_pIC50"]+=1
    assert score(improved).reward.iloc[0]>base
    improved=sample.copy();improved["CDK6_pIC50"]-=1
    assert score(improved).reward.iloc[0]>base
    pd.DataFrame(rows).to_csv(out/"reward_summary.csv",index=False)
    all_d.sort_values("reward",ascending=False).drop_duplicates("SMILES").head(100).to_csv(out/"top100_baseline.csv",index=False)
    (out/"reward_audit.json").write_text(json.dumps(dict(weights=WEIGHTS,runs=len(rows),n=len(all_d),monotonicity="PASS",uncertainty="final assessment only",toxicity="NOT_ASSESSED",diversity="batch-level evaluation only"),indent=2))
if __name__=="__main__": main()
