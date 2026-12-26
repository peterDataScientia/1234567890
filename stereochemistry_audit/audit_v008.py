import csv,json,pathlib
from rdkit import Chem
p=pathlib.Path("stereochemistry_audit")
rows=list(csv.DictReader((p/"results/audit_v0.0.7.csv").open()))
ref=next(csv.DictReader((p/"references/indirubin_v0.0.4.csv").open()))
for r in rows:
    n=r["name"]
    r["integrated_status"]=r["status"]
    r["evidence_note"]=""
    if n=="Indirubin":
        a=Chem.MolFromSmiles(r["candidate_smiles"]); b=Chem.MolFromSmiles(ref["smiles"])
        r["integrated_status"]="ALTERNATE_REFERENCE_MATCH" if Chem.MolToInchiKey(a)==Chem.MolToInchiKey(b) else "REVIEW"
        r["evidence_note"]=ref["source"]+"; PubChem discrepancy retained"
    elif n=="Fulvestrant":
        r["integrated_status"]="MIXTURE_REVIEW"
        r["evidence_note"]="EMA supports sulfoxide diastereomer mixture; verify exact identity independently"
    elif n=="Indirubin-5-sulfonic acid":
        r["evidence_note"]="Proposed CID 3708 requires independent retrieval and identity confirmation"
    elif n in ("Compound B","Compound C"):
        r["evidence_note"]="Figure 1B visual interpretation; synthetic methods confirmation pending"
    elif n=="VI 16832":
        r["evidence_note"]="Manufacturer reference required"
    r["figure_verified"]="NO"
out=p/"results"
with (out/"audit_v0.0.8.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/"summary_v0.0.8.json").write_text(json.dumps({"count":len(rows),"statuses":{s:sum(r["integrated_status"]==s for r in rows) for s in sorted(set(r["integrated_status"] for r in rows))},"figure_verified":False},indent=2))
