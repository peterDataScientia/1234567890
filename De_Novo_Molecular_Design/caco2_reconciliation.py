"""Reconcile raw Caco2 mirror records without forcing a target count."""
from pathlib import Path
import hashlib,json,io,requests
import pandas as pd
from rdkit import Chem,rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
URL="https://huggingface.co/datasets/scikit-fingerprints/TDC_caco2_wang/resolve/19942bc947aa290cd639911d3aa70b07106a8912/tdc_caco2_wang.csv"
def main():
    r=requests.get(URL,timeout=60);r.raise_for_status()
    sha=hashlib.sha256(r.content).hexdigest()
    assert sha=="3d6e0385d8e92802c564d37a79c25955de3a78bdba53a66b24f858d0dd0a3e3f"
    d=pd.read_csv(io.BytesIO(r.content));assert len(d)==910 and {"SMILES","Y"}.issubset(d.columns)
    d.insert(0,"source_row",range(1,len(d)+1))
    d["Y_numeric"]=pd.to_numeric(d.Y,errors="coerce")
    def keys(s):
        m=Chem.MolFromSmiles(str(s))
        if m is None or not m.GetNumAtoms():return (None,)*4
        p=rdMolStandardize.FragmentParent(m)
        return Chem.MolToSmiles(m),Chem.MolToSmiles(m,isomericSmiles=False),Chem.MolToInchiKey(m),Chem.MolToSmiles(p)
    cols=["canonical","nonisomeric","inchikey","fragment_parent"]
    d[cols]=pd.DataFrame([keys(s) for s in d.SMILES],index=d.index)
    out=Path(__file__).resolve().parent/"caco2_reconciliation_outputs";out.mkdir(exist_ok=True)
    report={"source":URL,"sha256":sha,"rdkit":rdBase.rdkitVersion,"raw_rows":len(d),"reference_reported_count":906,"missing_or_nonnumeric_Y":int(d.Y_numeric.isna().sum()),"invalid_smiles":int(d.canonical.isna().sum()),"exact_duplicate_records":int(d.duplicated(["SMILES","Y"]).sum()),"groups":{}}
    for c in ["SMILES"]+cols:
        v=d.dropna(subset=[c]);g=v.groupby(c).Y_numeric.agg(["size","count","nunique","min","max"]).reset_index()
        dup=g[g["size"]>1]
        report["groups"][c]={"unique":len(g),"duplicate_excess":len(v)-len(g),"duplicate_groups":len(dup),"conflicting_value_groups":int((dup["nunique"]>1).sum())}
        v[v[c].isin(dup[c])].to_csv(out/f"duplicates_{c}.csv",index=False)
        dup.to_csv(out/f"groups_{c}.csv",index=False)
    d.to_csv(out/"all_records_audited.csv",index=False)
    report["interpretation"]="Counts alone cannot establish provenance or explain upstream preprocessing. No records removed."
    (out/"reconciliation.json").write_text(json.dumps(report,indent=2))
    print("AUDIT",json.dumps(report),flush=True)
if __name__=="__main__":main()
