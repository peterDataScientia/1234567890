import csv,json,pathlib
from rdkit import Chem
from rdkit.Chem import Draw,rdFMCS
from rdkit.Chem.MolStandardize import rdMolStandardize
p=pathlib.Path("stereochemistry_audit")
rows=list(csv.DictReader((p/"data/candidates_v0.0.7.csv").open()))
refs=list(csv.DictReader((p/"references/indirubin_sulfonate_v0.0.10.csv").open()))
r=next(r for r in rows if r["Name"]=="Indirubin-5-sulfonic acid")
a=Chem.MolFromSmiles(r["SMILES"]); b=Chem.MolFromSmiles(refs[1]["smiles"])
t=rdMolStandardize.TautomerEnumerator()
def key(m): return Chem.MolToSmiles(m,isomericSmiles=False)
mcs=rdFMCS.FindMCS([a,b],timeout=30,ringMatchesRingOnly=True,completeRingsOnly=True)
out=p/"results"
result={"candidate":Chem.MolToInchiKey(a),"reference":Chem.MolToInchiKey(b),"same_graph":key(a)==key(b),"same_canonical_tautomer":key(t.Canonicalize(a))==key(t.Canonicalize(b)),"mcs_atoms":mcs.numAtoms,"mcs_timed_out":mcs.canceled,"heavy_atoms":[a.GetNumHeavyAtoms(),b.GetNumHeavyAtoms()],"reference_source":refs[1]["url"],"figure_verified":False}
(out/"resolution_v0.0.10.json").write_text(json.dumps(result,indent=2))
(out/"sulfonate_comparison_v0.0.10.svg").write_text(Draw.MolsToGridImage([a,b],molsPerRow=2,subImgSize=(450,300),legends=["Current candidate","Provisional manufacturer reference"],useSVG=True))
r["SMILES"]=refs[1]["smiles"]
with (out/"provisional_candidates_v0.0.10.csv").open("w",newline="") as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(out/"Figure4_PROVISIONAL_v0.0.10.svg").write_text(Draw.MolsToGridImage([Chem.MolFromSmiles(r["SMILES"]) for r in rows],molsPerRow=3,subImgSize=(400,270),legends=[r["Name"] for r in rows],useSVG=True))
