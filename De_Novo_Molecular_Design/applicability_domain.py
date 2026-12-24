"""Target-specific nearest-neighbor applicability domain; training-only calibration."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
ROOT=Path(__file__).resolve().parent
TARGETS=("CDK2","CDK4","CDK6")
GEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
def mol(s):
    m=Chem.MolFromSmiles(str(s))
    if m is None or not m.GetNumAtoms(): raise ValueError("Invalid molecule")
    return m
def canonical(s): return Chem.MolToSmiles(mol(s),isomericSmiles=True)
def identity(s): return Chem.MolToSmiles(mol(s),isomericSmiles=False)
def scaffold(s): return MurckoScaffold.MurckoScaffoldSmiles(mol=mol(s),includeChirality=False) or "__ACYCLIC__"
def fp(s): return GEN.GetFingerprint(mol(s))
class CDKDomain:
    def __init__(self):
        self.refs={}; self.thresholds={}; self.calibration={}
        for t in TARGETS:
            d=pd.read_csv(ROOT/"data"/f"{t}_provisional_model_ready.csv")
            h=pd.read_csv(ROOT/"data"/f"{t}_test_predictions.csv")
            d["canonical"]=d.SMILES.map(canonical)
            held=set(h.SMILES.map(canonical))
            assert held <= set(d.canonical)
            tr=d.loc[~d.canonical.isin(held)].copy()
            # Match historical training reference definition; additionally audit identity overlap.
            assert not set(tr.canonical)&held
            tr=tr.drop_duplicates("canonical")
            ids=tr.canonical.map(identity).tolist()
            groups=tr.canonical.map(scaffold).tolist()
            fps=[fp(s) for s in tr.canonical]
            scores=[]
            for i,f in enumerate(fps):
                sim=DataStructs.BulkTanimotoSimilarity(f,fps)
                eligible=[v for j,v in enumerate(sim) if groups[j]!=groups[i] and ids[j]!=ids[i]]
                if not eligible: raise ValueError("No cross-scaffold reference")
                scores.append(max(eligible))
            threshold=float(np.quantile(scores,0.05))
            self.refs[t]=fps
            self.thresholds[t]=threshold
            self.calibration[t]=dict(n_train=len(tr),n_holdout=len(h),threshold=threshold,
                training_cross_scaffold_coverage=float(np.mean(np.array(scores)>=threshold)),
                holdout_identity_overlap=len(set(ids)&set(h.SMILES.map(identity))),
                holdout_scaffold_overlap=len(set(groups)&set(h.SMILES.map(scaffold))))
    def predict(self,smiles):
        d=pd.DataFrame({"SMILES":list(smiles)})
        fps=[fp(s) for s in d.SMILES]
        for t in TARGETS:
            d[t+"_similarity"]=[max(DataStructs.BulkTanimotoSimilarity(f,self.refs[t])) for f in fps]
            d[t+"_in_AD"]=d[t+"_similarity"]>=self.thresholds[t]
        d["joint_similarity"]=d[[t+"_similarity" for t in TARGETS]].min(axis=1)
        d["joint_in_AD"]=d[[t+"_in_AD" for t in TARGETS]].all(axis=1)
        return d
def main():
    domain=CDKDomain()
    out=ROOT/"ad_outputs";out.mkdir(exist_ok=True)
    report={}
    for t in TARGETS:
        h=pd.read_csv(ROOT/"data"/f"{t}_test_predictions.csv")
        p=domain.predict(h.SMILES)
        p["observed"]=h.observed
        p["predicted"]=h.predicted
        p["error"]=p.predicted-p.observed
        inside=p[t+"_in_AD"]
        def metrics(mask):
            e=p.loc[mask,"error"].to_numpy()
            return dict(n=len(e),rmse=float(np.sqrt(np.mean(e**2))) if len(e) else None,mae=float(np.mean(abs(e))) if len(e) else None)
        report[t]={**domain.calibration[t],"holdout_coverage":float(inside.mean()),"inside":metrics(inside),"outside":metrics(~inside)}
        p.to_csv(out/f"{t}_holdout_AD.csv",index=False)
    print(json.dumps(report,indent=2))
    (out/"ad_audit.json").write_text(json.dumps(report,indent=2))
    rows=[]
    for path in sorted((ROOT/"evaluation_outputs").glob("molecules_T*_seed*.csv")):
        d=pd.read_csv(path)
        p=domain.predict(d.SMILES)
        d=pd.concat([d,p.drop(columns="SMILES")],axis=1)
        dual=d.dual_pIC50>=6
        selective=dual&(d.joint_selectivity_fold>=10)
        row=dict(run=path.stem,n=len(d),joint_coverage=float(d.joint_in_AD.mean()),
                 dual_hits_in_AD=int((dual&d.joint_in_AD).sum()),selective_hits_in_AD=int((selective&d.joint_in_AD).sum()))
        row.update({t+"_coverage":float(d[t+"_in_AD"].mean()) for t in TARGETS})
        rows.append(row)
        print(json.dumps(row))
        d.to_csv(out/path.name,index=False)
    if len(rows)!=9: raise RuntimeError("Expected nine baseline runs")
    pd.DataFrame(rows).to_csv(out/"baseline_AD_summary.csv",index=False)
if __name__=="__main__": main()
