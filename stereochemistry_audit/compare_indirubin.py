import csv,json,pathlib
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
p=pathlib.Path("stereochemistry_audit")
a=next(r for r in csv.DictReader((p/"data/candidates_v0.0.1.csv").open()) if r["Name"]=="Indirubin")
b=next(csv.DictReader((p/"references/indirubin_v0.0.4.csv").open()))
m,n=Chem.MolFromSmiles(a["SMILES"]),Chem.MolFromSmiles(b["smiles"])
assert m is not None and n is not None
def nostereo(x):
    x=Chem.Mol(x); Chem.RemoveStereochemistry(x); return x
def info(x):
    return {"smiles":Chem.MolToSmiles(x),"inchikey":Chem.MolToInchiKey(x),"stereo":[str(s.descriptor) for s in Chem.FindPotentialStereo(x)]}
e=rdMolStandardize.TautomerEnumerator()
result={"candidate":info(m),"reference":info(n),"source":b["source"],"same_graph_without_stereo":Chem.MolToSmiles(nostereo(m))==Chem.MolToSmiles(nostereo(n)),"same_canonical_tautomer_without_stereo":Chem.MolToSmiles(e.Canonicalize(nostereo(m)))==Chem.MolToSmiles(e.Canonicalize(nostereo(n))),"figure_verified":False}
(p/"results/indirubin_v0.0.4.json").write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
