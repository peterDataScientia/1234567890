"""Exact full InChIKey lookup; absence is database-specific, not patent novelty."""
import json,time
from pathlib import Path
import requests,pandas as pd
from rdkit import Chem
ROOT=Path(__file__).resolve().parent
def get(url,params=None):
    for i in range(4):
        try:
            r=requests.get(url,params=params,timeout=30)
            if r.status_code in (200,404):return r
        except requests.RequestException:pass
        time.sleep(2**i)
    return None
def main():
    d=pd.read_csv(ROOT/"novelty_outputs/candidate_novelty.csv")
    out=ROOT/"external_novelty_outputs";out.mkdir(exist_ok=True)
    rows=[]
    for s in d.SMILES:
        key=Chem.MolToInchiKey(Chem.MolFromSmiles(s));assert key
        p=get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{key}/cids/JSON")
        ps="UNRESOLVED";ids=[]
        if p is not None:
            j=p.json()
            if p.status_code==200:
                ids=j.get("IdentifierList",{}).get("CID",[]);ps="MATCH" if ids else "UNRESOLVED"
            elif j.get("Fault",{}).get("Code")=="PUGREST.NotFound":ps="NO_MATCH"
        time.sleep(.3)
        c=get("https://www.ebi.ac.uk/chembl/api/data/molecule.json",{"molecule_structures__standard_inchi_key":key,"limit":100})
        cs="UNRESOLVED";ci=[]
        if c is not None and c.status_code==200:
            j=c.json();ci=[m["molecule_chembl_id"] for m in j.get("molecules",[]) if (m.get("molecule_structures") or {}).get("standard_inchi_key")==key]
            if ci:cs="MATCH"
            elif j.get("page_meta",{}).get("total_count")==0:cs="NO_MATCH"
        rows.append(dict(SMILES=s,InChIKey=key,pubchem_status=ps,pubchem_CIDs=";".join(map(str,ids)),chembl_status=cs,chembl_IDs=";".join(ci)))
        print("LOOKUP",key,ps,cs,flush=True)
        time.sleep(.3)
    a=pd.DataFrame(rows);a.to_csv(out/"external_novelty.csv",index=False)
    report={"n":len(a),"pubchem":a.pubchem_status.value_counts().to_dict(),"chembl":a.chembl_status.value_counts().to_dict(),"no_match_both":int(((a.pubchem_status=="NO_MATCH")&(a.chembl_status=="NO_MATCH")).sum()),"scope":"exact full standard InChIKey only; no patent or connectivity-wide search"}
    (out/"external_audit.json").write_text(json.dumps(report,indent=2));print("AUDIT",json.dumps(report),flush=True)
if __name__=="__main__":main()
