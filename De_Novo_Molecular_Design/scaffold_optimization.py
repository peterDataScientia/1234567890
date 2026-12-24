"""E5: deterministic scaffold-preserving single-site analogue search, not RL."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from rdkit import Chem,RDLogger
from cdk_reinforce_admet import Scorer
from applicability_domain import identity,scaffold
from pareto_selection import nondominated
ROOT=Path(__file__).resolve().parent
RDLogger.DisableLog('rdApp.*')
def analogues(s):
    m=Chem.MolFromSmiles(s);g=scaffold(s)
    # Single substitutions at hydrogen-bearing aromatic carbon sites.
    for a in m.GetAtoms():
        if a.GetAtomicNum()!=6 or not a.GetIsAromatic() or a.GetTotalNumHs()<1:continue
        for frag in ['F','Cl','C','OC','C#N','C(F)(F)F','O','CC','C(=O)N']:
            f=Chem.MolFromSmiles(frag)
            r=Chem.RWMol(Chem.CombineMols(m,f))
            r.AddBond(a.GetIdx(),m.GetNumAtoms(),Chem.BondType.SINGLE)
            try:
                x=r.GetMol();Chem.SanitizeMol(x)
                t=Chem.MolToSmiles(x,isomericSmiles=True)
                if scaffold(t)==g:yield t,a.GetIdx(),frag
            except Exception:continue
def main():
    out=ROOT/'scaffold_outputs';out.mkdir(exist_ok=True)
    scorer=Scorer()
    train=pd.read_csv(ROOT/'data/prepared/generator_train.csv')
    p=scorer.engine.predict(train.SMILES.tolist())
    seeds=p[(p.dual_pIC50>=6)&(p.selectivity_margin>=1)].copy()
    seeds.to_csv(out/'training_seeds.csv',index=False)
    known=set(scorer.known)
    provenance=[]
    for s in seeds.SMILES:
        for t,site,frag in analogues(s):
            if identity(t) not in known:
                provenance.append(dict(SMILES=t,parent=s,site=site,substituent=frag,scaffold=scaffold(t)))
    prov=pd.DataFrame(provenance,columns=['SMILES','parent','site','substituent','scaffold'])
    prov.to_csv(out/'provenance.csv',index=False)
    assert len(prov)>0,'No eligible analogues'
    smiles=sorted(prov.SMILES.unique())
    d=pd.concat([scorer(smiles[i:i+128]) for i in range(0,len(smiles),128)],ignore_index=True)
    d['dual_lower']=np.minimum(d.CDK2_pIC50-1.7527680564,d.CDK4_pIC50-1.3342881651)
    d['conservative_margin']=d.dual_lower-d.CDK6_pIC50-1.3002875743
    d['point_feasible']=(d.dual_pIC50>=6)&(d.selectivity_margin>=1)&d.joint_in_AD&d.novel_known
    d['strict_feasible']=d.point_feasible&d.property_screen_pass
    d['robust_feasible']=d.strict_feasible&(d.dual_lower>=6)&(d.conservative_margin>=1)
    d['neg_SA']=-d.SA_score
    objectives=['dual_pIC50','selectivity_margin','ADMET_desirability','QED','neg_SA','joint_similarity']
    d.to_csv(out/'all_analogues.csv',index=False)
    for name,mask in [('point',d.point_feasible),('strict',d.strict_feasible),('robust',d.robust_feasible)]:
        q=d[mask];q.to_csv(out/(name+'_candidates.csv'),index=False)
        q.loc[nondominated(q[objectives].to_numpy())].to_csv(out/(name+'_pareto.csv'),index=False)
    report=dict(training_seeds=len(seeds),enumeration_records=len(prov),unique_analogues=len(d),point=int(d.point_feasible.sum()),strict=int(d.strict_feasible.sum()),robust=int(d.robust_feasible.sum()),mean_ADMET=float(d.ADMET_desirability.mean()),status='exploratory_QSAR_guided_analogue_search')
    print('AUDIT '+json.dumps(report),flush=True)
    (out/'audit.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
