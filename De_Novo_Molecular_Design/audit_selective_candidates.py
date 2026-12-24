"""Audit selective candidates without retraining or changing thresholds."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
from rdkit import Chem
ROOT=Path(__file__).resolve().parent
def main():
    out=ROOT/"candidate_audit_outputs";out.mkdir(exist_ok=True)
    rows=[];hits=[]
    for p in sorted((ROOT/"rl_diversity_outputs").glob("RL_*.csv")):
        d=pd.read_csv(p)
        dual=d[["CDK2_pIC50","CDK4_pIC50"]].min(axis=1)
        margin=dual-d.CDK6_pIC50
        assert np.allclose(margin,d.selectivity_margin)
        assert np.allclose(10**margin,d.joint_selectivity_fold)
        d["dual_lower"]=np.minimum(d.CDK2_pIC50-1.7527680564,d.CDK4_pIC50-1.3342881651)
        d["conservative_margin"]=d.dual_lower-(d.CDK6_pIC50+1.3002875743)
        d["conservative_fold"]=10**d.conservative_margin
        d["identity"]=d.SMILES.map(lambda s:Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=False))
        d["run"]=p.stem
        h=d[(dual>=6)&(margin>=1)].copy()
        hits.append(h)
        row=dict(run=p.stem,n=len(d),dual_hits=int((dual>=6).sum()),selective_hits=len(h),max_margin=float(margin.max()),margin_quantiles={str(q):float(margin.quantile(q)) for q in [0,.25,.5,.75,.9,.95,.99,1]})
        rows.append(row);print(json.dumps(row),flush=True)
    assert len(rows)==9
    h=pd.concat(hits,ignore_index=True)
    h.to_csv(out/"selective_hits_all.csv",index=False)
    unique=h.drop_duplicates("identity")
    unique.to_csv(out/"selective_candidates.csv",index=False)
    for r in unique.to_dict("records"):print("CANDIDATE "+json.dumps(r,default=str),flush=True)
    audit=dict(runs=rows,hit_records=len(h),unique_identities=len(unique),novel_known=int(unique.novel_known.sum()),joint_AD=int(unique.joint_in_AD.sum()),conservative_selective=int(((unique.dual_lower>=6)&(unique.conservative_margin>=1)&unique.joint_in_AD).sum()),uncertainty="global OOF residual halfwidths; not simultaneous calibrated intervals",toxicity="NOT_ASSESSED")
    (out/"candidate_audit.json").write_text(json.dumps(audit,indent=2))
    print("AUDIT "+json.dumps({k:v for k,v in audit.items() if k!="runs"}),flush=True)
if __name__=="__main__":main()
