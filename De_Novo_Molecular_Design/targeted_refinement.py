import json
from pathlib import Path
import pandas as pd,numpy as np
from rdkit import Chem
from cdk_reinforce_admet import Scorer
from applicability_domain import identity,scaffold
from pareto_selection import nondominated
ROOT=Path(__file__).resolve().parent
def failures(r):
    return ';'.join(k for k,b in [('MW',150<=r.MW<=650),('logP',r.logP<=5),('TPSA',r.TPSA<=140),('HBD',r.HBD<=5),('HBA',r.HBA<=10),('RotB',r.RotB<=10),('fragments',r.fragments==1),('QED',r.QED>=.5),('SA',r.SA_score<=5),('PAINS',r.PAINS_count==0),('BRENK',r.BRENK_count==0)] if not b)
def edits(s):
    m=Chem.MolFromSmiles(s);g=scaffold(s)
    # Remove a terminal acyclic branch or replace it with a small polar substituent.
    for bond in m.GetBonds():
        if bond.IsInRing() or bond.GetBondType()!=Chem.BondType.SINGLE:continue
        a,b=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
        cut=Chem.RWMol(m);cut.RemoveBond(a,b)
        parts=Chem.GetMolFrags(cut)
        if len(parts)!=2:continue
        for keep,drop in [parts,parts[::-1]]:
            if len(drop)>8 or any(m.GetAtomWithIdx(i).IsInRing() for i in drop):continue
            anchor=a if a in keep else b
            for frag in ['', 'F','O','C','OC','C#N','C(=O)N','N']:
                try:
                    r=Chem.RWMol(m)
                    for i in sorted(drop,reverse=True):r.RemoveAtom(i)
                    idx=anchor-sum(i<anchor for i in drop)
                    if frag:
                        f=Chem.MolFromSmiles(frag);n=r.GetNumAtoms()
                        r=Chem.RWMol(Chem.CombineMols(r.GetMol(),f));r.AddBond(idx,n,Chem.BondType.SINGLE)
                    x=r.GetMol();Chem.SanitizeMol(x)
                    t=Chem.MolToSmiles(x,isomericSmiles=True)
                    if t!=s and scaffold(t)==g:yield t,frag or 'H'
                except Exception:continue
def main():
    out=ROOT/'refinement_outputs';out.mkdir(exist_ok=True)
    paths=list((ROOT/'scaffold_outputs').rglob('point_candidates.csv'));assert len(paths)==1
    p=pd.read_csv(paths[0]);assert len(p)==20
    p['failed_criteria']=p.apply(failures,axis=1)
    p.to_csv(out/'parent_failure_audit.csv',index=False)
    print('AUDIT FAILURES '+json.dumps(p.failed_criteria.str.get_dummies(sep=';').sum().to_dict()),flush=True)
    scorer=Scorer();prov=[]
    for s in p.SMILES:
        for t,f in edits(s):
            if identity(t) not in scorer.known:prov.append(dict(SMILES=t,parent=s,replacement=f))
    v=pd.DataFrame(prov,columns=['SMILES','parent','replacement']).drop_duplicates()
    v.to_csv(out/'provenance.csv',index=False)
    smiles=sorted(set(v.SMILES)-set(p.SMILES));assert smiles
    d=pd.concat([scorer(smiles[i:i+128]) for i in range(0,len(smiles),128)],ignore_index=True)
    d['failed_criteria']=d.apply(failures,axis=1)
    d['dual_lower']=np.minimum(d.CDK2_pIC50-1.7527680564,d.CDK4_pIC50-1.3342881651)
    d['conservative_margin']=d.dual_lower-d.CDK6_pIC50-1.3002875743
    d['point']=(d.dual_pIC50>=6)&(d.selectivity_margin>=1)&d.joint_in_AD&d.novel_known
    d['strict']=d.point&d.property_screen_pass
    d['robust']=d.strict&(d.dual_lower>=6)&(d.conservative_margin>=1)
    d['neg_SA']=-d.SA_score
    d.to_csv(out/'all_refined.csv',index=False)
    for k in ['point','strict','robust']:
        q=d[d[k]];q.to_csv(out/(k+'_candidates.csv'),index=False)
        q.loc[nondominated(q[['dual_pIC50','selectivity_margin','ADMET_desirability','QED','neg_SA','joint_similarity']].to_numpy())].to_csv(out/(k+'_pareto.csv'),index=False)
    report=dict(n=len(d),point=int(d.point.sum()),strict=int(d.strict.sum()),robust=int(d.robust.sum()),mean_ADMET=float(d.ADMET_desirability.mean()))
    print('AUDIT '+json.dumps(report),flush=True);(out/'audit.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
