import pandas as pd, numpy as np, sklearn, json
from sklearn.model_selection import GroupKFold
from pathlib import Path
out=Path("audits/C14_FOLD_AUDIT/results")
out.mkdir(parents=True,exist_ok=True)
rows=[]
for t,n in [('CDK2',1653),('CDK4',1074),('CDK6',660)]:
 d=pd.read_csv(f'original/files/{t}_provisional_model_ready.csv')
 h=pd.read_csv(f'original/CDK_pilot_results/{t}_test_predictions.csv')
 tr=d[~d.SMILES.isin(h.SMILES)].reset_index(drop=True)
 assert len(tr)==n
 g=tr.scaffold.fillna('').astype(str).to_numpy()
 y=tr.pIC50.to_numpy()
 assert not set(g)&set(d[d.SMILES.isin(h.SMILES)].scaffold.fillna('').astype(str))
 for k in [4,5,10]:
  for f,(i,j) in enumerate(GroupKFold(k).split(np.zeros((n,1)),y,g),1):
   assert not set(g[i])&set(g[j])
   rows.append(dict(target=t,k=k,fold=f,n_train=len(i),n_validation=len(j),scaffolds=len(set(g[j])),mean_pIC50=float(y[j].mean()),sd_pIC50=float(y[j].std()),largest_scaffold=int(pd.Series(g[j]).value_counts().max())))
df=pd.DataFrame(rows)
df.to_csv(out/'folds.csv',index=False)
s=df.groupby(['target','k']).agg(n_min=('n_validation','min'),n_max=('n_validation','max'),scaffold_min=('scaffolds','min'),scaffold_max=('scaffolds','max'),mean_min=('mean_pIC50','min'),mean_max=('mean_pIC50','max')).reset_index()
s['mean_range']=s.mean_max-s.mean_min
s.to_csv(out/'summary.csv',index=False)
(out/'provenance.json').write_text(json.dumps(dict(sklearn=sklearn.__version__,numpy=np.__version__,pandas=pd.__version__,commit='a11a8b842f813eff9989c5a009e25bb6f810ee42',method='GroupKFold default; development only; no fitting'),indent=2))
print(s.to_string(index=False))
