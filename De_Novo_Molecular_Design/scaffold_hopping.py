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
    # Ring atom bioisosteric substitutions, preserving connectivity.
    for atom in m.GetAtoms():
        if not atom.IsInRing():continue
        z=atom.GetAtomicNum()
        if atom.GetIsAromatic():
            options=[7] if z==6 and atom.GetTotalNumHs()==1 else ([6] if z==7 and atom.GetDegree()==2 and atom.GetTotalNumHs()==0 and atom.GetFormalCharge()==0 else [])
        else:
            options=[7,8] if z==6 and atom.GetDegree()==2 and atom.GetTotalNumHs()==2 else ([6] if z in (7,8) and atom.GetDegree()==2 and atom.GetFormalCharge()==0 else [])
        for new in options:
            try:
                r=Chem.RWMol(m);a=r.GetAtomWithIdx(atom.GetIdx());a.SetAtomicNum(new);a.SetNumExplicitHs(0);a.SetNoImplicit(False)
                x=r.GetMol();Chem.SanitizeMol(x)
                t=Chem.MolToSmiles(x,isomericSmiles=True)
                if scaffold(t)!=g:yield t,f'ring_atom_{atom.GetIdx()}_{z}_to_{new}'
            except Exception:continue
def main():
    out=ROOT/'hopping_outputs';out.mkdir(exist_ok=True)
    paths=list((ROOT/'refinement_outputs').rglob('point_candidates.csv'));assert len(paths)==1
    p=pd.read_csv(paths[0]);assert len(p)==108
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
