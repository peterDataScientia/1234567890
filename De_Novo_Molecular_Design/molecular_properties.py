"""Molecular property profiling; structural alerts are not toxicity predictions."""
from pathlib import Path
import json
import pandas as pd
from rdkit import Chem
from rdkit.Chem import QED, Descriptors, Crippen, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Contrib.SA_Score import sascorer
ROOT=Path(__file__).resolve().parent
LIMITS={"MW_min":150,"MW_max":650,"logP_max":5,"TPSA_max":140,"HBD_max":5,"HBA_max":10,"RotB_max":10,"QED_min":0.5,"SA_max":5}
def catalog(kind):
    p=FilterCatalogParams();p.AddCatalog(kind);return FilterCatalog(p)
PAINS=catalog(FilterCatalogParams.FilterCatalogs.PAINS)
BRENK=catalog(FilterCatalogParams.FilterCatalogs.BRENK)
def profile(s):
    m=Chem.MolFromSmiles(str(s))
    if m is None or not m.GetNumAtoms(): raise ValueError("Invalid molecule")
    p=dict(MW=Descriptors.MolWt(m),logP=Crippen.MolLogP(m),TPSA=rdMolDescriptors.CalcTPSA(m),
           HBD=Lipinski.NumHDonors(m),HBA=Lipinski.NumHAcceptors(m),RotB=rdMolDescriptors.CalcNumRotatableBonds(m),
           QED=QED.qed(m),SA_score=sascorer.calculateScore(m),fragments=len(Chem.GetMolFrags(m)),
           formal_charge=Chem.GetFormalCharge(m))
    for name,cat in (("PAINS",PAINS),("BRENK",BRENK)):
        hits=sorted({x.GetDescription() for x in cat.GetMatches(m)})
        p[name+"_count"]=len(hits);p[name+"_alerts"]=";".join(hits)
    p["property_pass"]=bool(150<=p["MW"]<=650 and p["logP"]<=5 and p["TPSA"]<=140 and p["HBD"]<=5 and p["HBA"]<=10 and p["RotB"]<=10 and p["fragments"]==1)
    p["QED_SA_pass"]=bool(p["QED"]>=0.5 and p["SA_score"]<=5)
    p["alert_free"]=p["PAINS_count"]==0 and p["BRENK_count"]==0
    p["property_screen_pass"]=p["property_pass"] and p["QED_SA_pass"] and p["alert_free"]
    p["toxicity_status"]="NOT_ASSESSED"
    return p
def main():
    out=ROOT/"property_outputs";out.mkdir(exist_ok=True)
    rows=[]
    for path in sorted((ROOT/"uncertainty_outputs").glob("molecules_T*_seed*.csv")):
        d=pd.read_csv(path)
        p=pd.DataFrame([profile(s) for s in d.SMILES])
        for col in ("QED","SA_score"):
            if col in d:
                import numpy as np
                assert np.allclose(d[col],p[col],atol=1e-8,rtol=0)
        d=pd.concat([d.drop(columns=[c for c in p if c in d]),p],axis=1)
        row=dict(run=path.stem,n=len(d),property_pass=int(d.property_pass.sum()),QED_SA_pass=int(d.QED_SA_pass.sum()),
                 PAINS_flagged=int((d.PAINS_count>0).sum()),BRENK_flagged=int((d.BRENK_count>0).sum()),
                 property_screen_pass=int(d.property_screen_pass.sum()),
                 joint_AD_property_pass=int((d.property_screen_pass&d.joint_in_AD).sum()),
                 dual_hits_AD_property_pass=int((d.property_screen_pass&d.joint_in_AD&(d.dual_pIC50>=6)).sum()))
        rows.append(row);print(json.dumps(row),flush=True)
        d.to_csv(out/path.name,index=False)
    assert len(rows)==9
    pd.DataFrame(rows).to_csv(out/"property_summary.csv",index=False)
    (out/"property_audit.json").write_text(json.dumps(dict(limits=LIMITS,runs=len(rows),toxicity_status="NOT_ASSESSED",alerts="PAINS and BRENK are structural flags, not toxicity predictions"),indent=2))
if __name__=="__main__": main()
