import csv,json,pathlib
from rdkit import Chem
p=pathlib.Path("stereochemistry_audit")
rows=list(csv.DictReader((p/"results/audit_v0.0.8.csv").open()))
refs={
"Indirubin-5-sulfonic acid":("O=S(C1=CC2=C(NC(/C2=C3NC4=C(C=CC=C4)C/3=O)=O)C=C1)(O)=O","HY-111932"),
"VI 16832":("O=C1C=CC2=CN=C(NC3=CC=C(OCCN)C=C3)N=C2N1C4C(C5)CCC5C4","HY-18623")}
for r in rows:
    r.update(independent_reference="",reference_candidate_key="",reference_comparison="NOT_PERFORMED")
    if r["name"] in refs:
        s,source=refs[r["name"]]
        a,b=map(Chem.MolFromSmiles,[r["candidate_smiles"],s])
        r["independent_reference"]=source+"; supplied transcription, source retrieval pending"
        if a is not None and b is not None:
            r["reference_candidate_key"]=Chem.MolToInchiKey(b)
            r["reference_comparison"]="EXACT_KEY_MATCH" if Chem.MolToInchiKey(a)==Chem.MolToInchiKey(b) else "KEY_MISMATCH"
        else: r["reference_comparison"]="PARSE_ERROR"
    elif r["name"]=="Fulvestrant":
        r["independent_reference"]="FDA mixture claim; exact document and structure verification pending"
    elif r["name"] in ("Compound B","Compound C"):
        r["independent_reference"]="Dietrich et al. DOI 10.1158/2159-8290.CD-23-0954; synthetic methods confirmation pending"
out=p/"results"
with (out/"audit_v0.0.9.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/"summary_v0.0.9.json").write_text(json.dumps({"count":len(rows),"comparisons":[{k:r[k] for k in ("name","independent_reference","reference_candidate_key","reference_comparison","integrated_status")} for r in rows if r["independent_reference"]],"figure_verified":False},indent=2))
