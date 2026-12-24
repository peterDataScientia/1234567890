"""Pareto selection of frozen generated populations; no new molecule optimization."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from rdkit import Chem
ROOT=Path(__file__).resolve().parent
OBJECTIVES=["dual_pIC50","selectivity_margin","QED","neg_SA","joint_similarity"]
def nondominated(x):
    keep=np.ones(len(x),dtype=bool)
    for i in range(len(x)):
        keep[i]=not np.any(np.all(x>=x[i],axis=1)&np.any(x>x[i],axis=1))
    return keep
def main():
    out=ROOT/"pareto_outputs";out.mkdir(exist_ok=True)
    frames=[]
    for folder,label,pattern in [("rl_outputs","RL12A","RL_*.csv"),("rl_diversity_outputs","RL12B","RL_*.csv"),("rl_diversity_outputs","baseline","baseline_*.csv")]:
        paths=sorted((ROOT/folder).glob(pattern))
        assert len(paths)==(3 if label=="baseline" else 9)
        for p in paths:
            d=pd.read_csv(p);d["source"]=label;d["run"]=p.stem;frames.append(d)
    d=pd.concat(frames,ignore_index=True)
    d["identity"]=d.SMILES.map(lambda s:Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=False))
    d["neg_SA"]=-d.SA_score
    d["dual_lower"]=np.minimum(d.CDK2_pIC50-1.7527680564,d.CDK4_pIC50-1.3342881651)
    d["conservative_margin"]=d.dual_lower-d.CDK6_pIC50-1.3002875743
    d["point_selective"]=(d.dual_pIC50>=6)&(d.selectivity_margin>=1)
    d["robust_selective"]=(d.dual_lower>=6)&(d.conservative_margin>=1)
    d["strict_eligible"]=d.novel_known&d.joint_in_AD&d.property_screen_pass&d.point_selective
    d["robust_eligible"]=d.strict_eligible&d.robust_selective
    provenance=d.groupby("SMILES").source.agg(lambda s:";".join(sorted(set(s))))
    u=d.drop_duplicates("SMILES").copy()
    u["sources"]=u.SMILES.map(provenance)
    # Keep stereoisomers separate for model scoring; report nonisomeric identities separately.
    assert np.isfinite(u[OBJECTIVES].to_numpy()).all()
    eligible=u[u.novel_known&u.joint_in_AD&u.property_screen_pass].copy()
    exploratory=u[u.novel_known&u.joint_in_AD&u.property_pass&u.alert_free].copy()
    for name,pool in [("strict_property_front",eligible),("exploratory_front",exploratory)]:
        front=pool.loc[nondominated(pool[OBJECTIVES].to_numpy())].copy()
        front.sort_values(["selectivity_margin","dual_pIC50"],ascending=False).to_csv(out/(name+".csv"),index=False)
        print("FRONT "+json.dumps(dict(name=name,pool=len(pool),front=len(front),point_selective=int(front.point_selective.sum()),strict_eligible=int(front.strict_eligible.sum()),robust_eligible=int(front.robust_eligible.sum()))),flush=True)
    u.to_csv(out/"unique_population.csv",index=False)
    u[u.strict_eligible].to_csv(out/"qualified_point_candidates.csv",index=False)
    u[u.robust_eligible].to_csv(out/"qualified_robust_candidates.csv",index=False)
    report=dict(records=len(d),unique_smiles=len(u),unique_identities=u.identity.nunique(),strict_eligible=int(u.strict_eligible.sum()),robust_eligible=int(u.robust_eligible.sum()),objectives=OBJECTIVES,toxicity="NOT_ASSESSED")
    (out/"pareto_audit.json").write_text(json.dumps(report,indent=2))
    print("AUDIT "+json.dumps(report),flush=True)
if __name__=="__main__":main()
