"""Dataset identity and scaffold novelty audit of frozen Pareto candidates."""
from pathlib import Path
import json
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem import rdFingerprintGenerator
from rdkit import DataStructs
ROOT=Path(__file__).resolve().parent
def identity(m):return Chem.MolToSmiles(m,isomericSmiles=False)
def scaffold(m):return MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False)
def main():
    out=ROOT/"novelty_outputs";out.mkdir(exist_ok=True)
    known={};holdout=set();holdout_scaffolds=set()
    for t in ["CDK2","CDK4","CDK6"]:
        for s in pd.read_csv(ROOT/f"data/{t}_provisional_model_ready.csv").SMILES:
            m=Chem.MolFromSmiles(s);assert m is not None
            known[identity(m)]=m
        for s in pd.read_csv(ROOT/f"data/{t}_test_predictions.csv").SMILES:
            m=Chem.MolFromSmiles(s);assert m is not None
            holdout.add(identity(m));g=scaffold(m)
            if g:holdout_scaffolds.add(g)
    scaffolds={scaffold(m) for m in known.values()}-{""}
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
    keys=list(known);fps=[gen.GetFingerprint(known[k]) for k in keys]
    d=pd.read_csv(ROOT/"pareto_outputs/strict_property_front.csv")
    e=pd.read_csv(ROOT/"pareto_outputs/exploratory_front.csv")
    e=e[e.point_selective]
    d=pd.concat([d.assign(audit_group="strict_front"),e.assign(audit_group="exploratory_selective")],ignore_index=True).drop_duplicates("SMILES")
    rows=[]
    for r in d.to_dict("records"):
        m=Chem.MolFromSmiles(r["SMILES"]);assert m is not None
        i=identity(m);g=scaffold(m);sim=DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(m),fps);j=max(range(len(sim)),key=sim.__getitem__)
        r.update(dataset_novel=i not in known,scaffold=g,scaffold_novel=bool(g and g not in scaffolds),holdout_identity=i in holdout,holdout_scaffold=bool(g and g in holdout_scaffolds),nearest_known_smiles=keys[j],nearest_known_similarity=sim[j],pubchem_status="NOT_QUERIED",chembl_status="NOT_QUERIED")
        rows.append(r)
    a=pd.DataFrame(rows);a.to_csv(out/"candidate_novelty.csv",index=False)
    report=dict(n=len(a),known_identities=len(known),known_scaffolds=len(scaffolds),dataset_novel=int(a.dataset_novel.sum()),novel_scaffolds=int(a.scaffold_novel.sum()),holdout_identity=int(a.holdout_identity.sum()),holdout_scaffold=int(a.holdout_scaffold.sum()),external_novelty="NOT_VERIFIED")
    (out/"novelty_audit.json").write_text(json.dumps(report,indent=2))
    print("AUDIT "+json.dumps(report),flush=True)
    for r in a[a.point_selective].to_dict("records"):
        print("SELECTIVE "+json.dumps({k:r[k] for k in ["SMILES","scaffold","scaffold_novel","holdout_scaffold","nearest_known_smiles","nearest_known_similarity"]}),flush=True)
if __name__=="__main__":main()
