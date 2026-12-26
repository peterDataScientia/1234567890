import csv,pathlib
from rdkit import Chem
from rdkit.Chem import rdFMCS
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image
import cairosvg
p=pathlib.Path("stereochemistry_audit")
rows=list(csv.DictReader((p/"results/provisional_candidates_v0.0.10.csv").open()))
assert len(rows)==18
mols=[Chem.MolFromSmiles(r["SMILES"]) for r in rows[:4]]
mcs=rdFMCS.FindMCS(mols,timeout=120,ringMatchesRingOnly=True,completeRingsOnly=True,bondCompare=rdFMCS.BondCompare.CompareOrderExact)
assert not mcs.canceled
q=Chem.MolFromSmarts(mcs.smartsString)
print("MCS",mcs.numAtoms,mcs.numBonds,mcs.smartsString)
W,H=2400,3000
parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}"><rect width="100%" height="100%" fill="white"/>']
for i,r in enumerate(rows):
 m=Chem.MolFromSmiles(r["SMILES"]); assert m is not None,r["Name"]
 d=rdMolDraw2D.MolDraw2DSVG(740,400)
 o=d.drawOptions();o.clearBackground=False;o.bondLineWidth=3;o.padding=0.08
 if i<4:
  a=list(m.GetSubstructMatch(q))
  assert len(a)==mcs.numAtoms
  b=[m.GetBondBetweenAtoms(a[t.GetBeginAtomIdx()],a[t.GetEndAtomIdx()]).GetIdx() for t in q.GetBonds()]
  rings=[ring for ring in m.GetRingInfo().AtomRings() if len(ring)==6 and all(m.GetAtomWithIdx(j).GetAtomicNum()==6 and not m.GetAtomWithIdx(j).GetIsAromatic() for j in ring) and all(m.GetBondBetweenAtoms(ring[k],ring[(k+1)%6]).GetBondType()==Chem.BondType.SINGLE for k in range(6))]
  assert len(rings)==1,(r["Name"],rings)
  ring=rings[0]
  a=sorted(set(a)|set(ring))
  b=sorted(set(b)|{m.GetBondBetweenAtoms(ring[k],ring[(k+1)%6]).GetIdx() for k in range(6)})
  o.setHighlightColour((168/255,221/255,229/255))
  d.DrawMolecule(m,highlightAtoms=a,highlightBonds=b)
 else:
  d.DrawMolecule(m)
 d.FinishDrawing()
 s=d.GetDrawingText();s=s[s.index("<!-- END OF HEADER -->")+len("<!-- END OF HEADER -->"):s.rindex("</svg>")]
 x=45+(i%3)*780;y=35+(i//3)*490
 parts.append(f'<g transform="translate({x},{y})">{s}</g><text x="{x+370}" y="{y+445}" font-family="DejaVu Sans" font-weight="bold" font-size="30" text-anchor="middle">{r["Name"]}</text>')
def rounded(points,r=20):
 import math
 def toward(a,b):
  n=math.dist(a,b);return (a[0]+(b[0]-a[0])*r/n,a[1]+(b[1]-a[1])*r/n)
 s=[]
 for i,b in enumerate(points):
  a=toward(b,points[i-1]);c=toward(b,points[(i+1)%len(points)])
  s.append(f'{"M" if i==0 else "L"} {a[0]} {a[1]} Q {b[0]} {b[1]} {c[0]} {c[1]}')
 return " ".join(s)+" Z"
for pts,color in [([(25,20),(2375,20),(2375,505),(805,505),(805,995),(25,995)],"#b62d3b"), ([(825,525),(2375,525),(2375,2980),(25,2980),(25,1015),(825,1015)],"#222222")]:
 parts.append(f'<path d="{rounded(pts)}" fill="none" stroke="{color}" stroke-width="8"/>')
parts.append("</svg>")
out=p/"results"/"Figure4_CDK_v0.0.16"
out.with_suffix(".svg").write_text("".join(parts)) if False else None
svg=str(out)+".svg";png=str(out)+".png"
pathlib.Path(svg).write_text("".join(parts))
cairosvg.svg2png(url=svg,write_to=png)
im=Image.open(png);im.save(png,dpi=(600,600))
