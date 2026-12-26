import csv,json,pathlib
from rdkit import Chem
from rdkit.Chem import Draw,rdMolDescriptors
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers,StereoEnumerationOptions
p=pathlib.Path("stereochemistry_audit")
rows={r["Name"]:r for r in csv.DictReader((p/"data/candidates_v0.0.5.csv").open())}
mols=[];labels=[];report=[]
for name in ("Compound B","Compound C","INX-315"):
    m=Chem.MolFromSmiles(rows[name]["SMILES"])
    assert m is not None
    variants=[m] if name!="Compound C" else list(EnumerateStereoisomers(m,options=StereoEnumerationOptions(onlyUnassigned=True,unique=True)))
    for i,v in enumerate(variants):
        Chem.AssignStereochemistry(v,cleanIt=True,force=True)
        label=name+(f" candidate {i+1}" if name=="Compound C" else " candidate")
        mols.append(v);labels.append(label)
        report.append(dict(label=label,smiles=Chem.MolToSmiles(v),inchikey=Chem.MolToInchiKey(v),formula=rdMolDescriptors.CalcMolFormula(v),centres=Chem.FindMolChiralCenters(v,includeUnassigned=True),status="VISUAL_REVIEW_REQUIRED"))
out=p/"results"
out.mkdir(exist_ok=True)
(out/"BC_INX315_v0.0.6.svg").write_text(Draw.MolsToGridImage(mols,molsPerRow=2,subImgSize=(600,420),legends=labels,useSVG=True))
(out/"BC_INX315_v0.0.6.json").write_text(json.dumps(report,indent=2))
