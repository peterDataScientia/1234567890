import json,itertools
from pathlib import Path
import numpy as np,pandas as pd
from cdk_reinforce_admet import Scorer
from applicability_domain import canonical,identity,scaffold
ROOT=Path(__file__).resolve().parent
def main():
    out=ROOT/'feasibility_outputs';out.mkdir(exist_ok=True)
    scorer=Scorer()
    tables=[]
    for t in ['CDK2','CDK4','CDK6']:
        d=pd.read_csv(ROOT/'data'/f'{t}_provisional_model_ready.csv')
        h=pd.read_csv(ROOT/'data'/f'{t}_test_predictions.csv')
        d['SMILES']=d.SMILES.map(canonical)
        d[t+'_heldout']=d.SMILES.isin(set(h.SMILES.map(canonical)))
        assert not d.SMILES.duplicated().any()
        tables.append(d[['SMILES','pIC50',t+'_heldout']].rename(columns={'pIC50':t+'_observed'}))
    d=tables[0]
    for t in tables[1:]:d=d.merge(t,on='SMILES',how='outer',validate='one_to_one')
    obs=[t+'_observed' for t in ['CDK2','CDK4','CDK6']]
    d['observed_complete']=d[obs].notna().all(axis=1)
    d['observed_dual']=d[obs[:2]].min(axis=1,skipna=False)
    d['observed_margin']=d.observed_dual-d.CDK6_observed
    d['observed_selective']=d.observed_complete&(d.observed_dual>=6)&(d.observed_margin>=1)
    train=pd.read_csv(ROOT/'data/prepared/generator_train.csv')
    # Use only generator training corpus for predicted feasibility search.
    p=pd.concat([scorer(train.SMILES.iloc[i:i+128].tolist()) for i in range(0,len(train),128)],ignore_index=True)
    p['point']=(p.dual_pIC50>=6)&(p.selectivity_margin>=1)
    p['strict']=p.point&p.property_screen_pass
    p['dual_lower']=np.minimum(p.CDK2_pIC50-1.7527680564,p.CDK4_pIC50-1.3342881651)
    p['conservative_margin']=p.dual_lower-p.CDK6_pIC50-1.3002875743
    p['robust']=p.strict&(p.dual_lower>=6)&(p.conservative_margin>=1)
    d.to_csv(out/'observed_profiles.csv',index=False)
    p.to_csv(out/'training_predicted_profiles.csv',index=False)
    sim=p[['CDK2_similarity','CDK4_similarity','CDK6_similarity']].to_numpy()
    rows=[]
    # In-sample feasibility only; self-neighbors inflate similarities.
    # Independent reference panel excludes generator training identities and all QSAR holdouts.
    # Use cross-target support among training molecules, masking identical structures.
    from rdkit import DataStructs
    from applicability_domain import fp
    refs={}
    for t in ['CDK2','CDK4','CDK6']:
        q=pd.read_csv(ROOT/'data'/f'{t}_provisional_model_ready.csv')
        h=pd.read_csv(ROOT/'data'/f'{t}_test_predictions.csv')
        ss=[canonical(s) for s in q.SMILES if canonical(s) not in set(h.SMILES.map(canonical))]
        refs[t]=([identity(s) for s in ss],[fp(s) for s in ss])
    for j,t in enumerate(refs):
        ids,fps=refs[t]
        sim[:,j]=[max((v for v,k in zip(DataStructs.BulkTanimotoSimilarity(fp(s),fps),ids) if k!=identity(s)),default=0) for s in p.SMILES]
        p[t+'_nonself_similarity']=sim[:,j]
    for rho in itertools.product(np.arange(.3,.81,.1),repeat=3):
        inside=(sim>=rho).all(axis=1)
        rows.append(dict(rho2=rho[0],rho4=rho[1],rho6=rho[2],inside=int(inside.sum()),point=int((inside&p.point).sum()),strict=int((inside&p.strict).sum()),robust=int((inside&p.robust).sum())))
    pd.DataFrame(rows).to_csv(out/'AD_overlap_grid.csv',index=False)
    p.to_csv(out/'training_predicted_profiles.csv',index=False)
    report=dict(observed_union=len(d),observed_complete=int(d.observed_complete.sum()),observed_selective=int(d.observed_selective.sum()),training_n=len(p),predicted_selective=int(p.point.sum()),predicted_strict=int(p.strict.sum()),predicted_robust=int(p.robust.sum()),grid_combinations=len(rows),max_grid_strict=max(r['strict'] for r in rows),status='training feasibility descriptive; not independent validation')
    print('AUDIT '+json.dumps(report),flush=True)
    (out/'audit.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
