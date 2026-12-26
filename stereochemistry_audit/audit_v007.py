import csv, json, pathlib, time
from urllib.request import urlopen
from urllib.parse import quote
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors
root=pathlib.Path("stereochemistry_audit")
out=root/"results"
out.mkdir(exist_ok=True)
def props(m):
    return dict(formula=rdMolDescriptors.CalcMolFormula(m), key=Chem.MolToInchiKey(m), smiles=Chem.MolToSmiles(m), stereo=str([(str(s.type),s.centeredOn,str(s.specified),str(s.descriptor)) for s in Chem.FindPotentialStereo(m)]))
rows=[]
for row in csv.DictReader((root/"data/candidates_v0.0.7.csv").open()):
    name=row["Name"]
    result=dict(name=name,status="REVIEW",reason="",candidate_smiles=row["SMILES"])
    try:
        m=Chem.MolFromSmiles(row["SMILES"])
        if m is None: raise ValueError("Invalid candidate SMILES")
        result.update({"candidate_"+k:v for k,v in props(m).items()})
        if name in ("Compound B","Compound C"):
            raise ValueError("Original publication reference required")
        url="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"+quote(name,safe="")+"/property/SMILES,InChIKey,MolecularFormula/JSON"
        result["source"]=url
        with urlopen(url,timeout=30) as response:
            data=json.load(response)["PropertyTable"]["Properties"]
        if len(data)!=1: raise ValueError("Ambiguous reference")
        ref=data[0]
        result["cid"]=ref["CID"]
        r=Chem.MolFromSmiles(ref.get("SMILES") or ref.get("IsomericSMILES") or "")
        if r is None: raise ValueError("Reference SMILES unavailable")
        result.update({"reference_"+k:v for k,v in props(r).items()})
        a,b=props(m),props(r)
        if a["key"]!=b["key"]:
            result["status"]="FAIL"
            result["reason"]="Connectivity mismatch" if a["key"].split("-")[0]!=b["key"].split("-")[0] else "InChIKey mismatch; inspect stereo/protonation"
        else:
            result["status"]="REVIEW" if any(str(s.specified)=="Unspecified" for s in Chem.FindPotentialStereo(r)) else "DATABASE_MATCH"
            result["reason"]="Reference name lookup requires source identity and figure review"
    except Exception as e:
        result["reason"]=str(e)
    rows.append(result)
    time.sleep(0.3)
fields=sorted(set().union(*(r.keys() for r in rows)))
with (out/"audit_v0.0.7.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
(out/"summary_v0.0.7.json").write_text(json.dumps({"rdkit":rdBase.rdkitVersion,"count":len(rows),"statuses":{s:sum(r["status"]==s for r in rows) for s in sorted(set(r["status"] for r in rows))}},indent=2))
