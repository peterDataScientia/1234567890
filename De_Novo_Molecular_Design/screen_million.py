import gzip,json,argparse
import numpy as np,pandas as pd
from qsar_engine import CDKEngine,ROOT
from applicability_domain import CDKDomain,identity,scaffold
from molecular_properties import profile
OUT=ROOT/'million_screen';OUT.mkdir(exist_ok=True)
def main():
    a=argparse.ArgumentParser();a.add_argument('--shard',type=int,required=True);i=a.parse_args().shard
    with gzip.open(ROOT/'million_library/unique_molecules.smi.gz','rt') as f:s=[x.strip() for x in f if x.strip()]
    assert len(s)==len(set(s))==126268
    s=s[i::20];engine=CDKEngine()
    d=pd.concat([engine.predict(s[j:j+256]) for j in range(0,len(s),256)],ignore_index=True)
    d['dual_hit']=d.dual_pIC50>=6
    d['point_hit']=d.dual_hit&(d.selectivity_margin>=1)
    d.to_csv(OUT/f'predictions_{i}.csv.gz',index=False)
    q=d[d.point_hit].copy().reset_index(drop=True)
    known=set();held=set();heldsc=set()
    for t in ['CDK2','CDK4','CDK6']:
        known.update(pd.read_csv(ROOT/'data'/f'{t}_provisional_model_ready.csv').SMILES.map(identity))
        h=pd.read_csv(ROOT/'data'/f'{t}_test_predictions.csv').SMILES
        held.update(h.map(identity));heldsc.update(h.map(scaffold))
    heldsc.discard('__ACYCLIC__')
    if len(q):
        q=pd.concat([q,CDKDomain().predict(q.SMILES).drop(columns='SMILES'),pd.DataFrame([profile(s) for s in q.SMILES])],axis=1)
        q['novel_known']=~q.SMILES.map(identity).isin(known)
        q['holdout_clean']=~q.SMILES.map(identity).isin(held)&~q.SMILES.map(scaffold).isin(heldsc)
        q['qualified']=q.joint_in_AD&q.novel_known&q.holdout_clean&q.property_screen_pass
        q['dual_lower']=np.minimum(q.CDK2_pIC50-1.7527680564,q.CDK4_pIC50-1.3342881651)
        q['conservative_margin']=q.dual_lower-q.CDK6_pIC50-1.3002875743
        q['robust']=q.qualified&(q.dual_lower>=6)&(q.conservative_margin>=1)
    q.to_csv(OUT/f'hits_{i}.csv',index=False)
    report=dict(shard=i,n=len(d),dual=int(d.dual_hit.sum()),point=len(q),qualified=int(q.qualified.sum()) if len(q) else 0,robust=int(q.robust.sum()) if len(q) else 0)
    (OUT/f'audit_{i}.json').write_text(json.dumps(report));print('AUDIT '+json.dumps(report))
if __name__=='__main__':main()
