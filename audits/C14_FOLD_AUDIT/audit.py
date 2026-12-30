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
 for k in range(3,11):
  for f,(i,j) in enumerate(GroupKFold(k).split(np.zeros((n,1)),y,g),1):
   assert not set(g[i])&set(g[j])
   rows.append(dict(target=t,k=k,fold=f,n_train=len(i),n_validation=len(j),scaffolds=len(set(g[j])),mean_pIC50=float(y[j].mean()),sd_pIC50=float(y[j].std()),largest_scaffold=int(pd.Series(g[j]).value_counts().max()),largest_scaffold_fraction=float(pd.Series(g[j]).value_counts().max()/len(j)),train_fraction=len(i)/n,scaffold_leakage=0))
df=pd.DataFrame(rows)
df.to_csv(out/'folds.csv',index=False)
s=df.groupby(['target','k']).agg(n_min=('n_validation','min'),n_max=('n_validation','max'),scaffold_min=('scaffolds','min'),scaffold_max=('scaffolds','max'),mean_min=('mean_pIC50','min'),mean_max=('mean_pIC50','max'),sd_min=('sd_pIC50','min'),sd_max=('sd_pIC50','max'),max_scaffold_fraction=('largest_scaffold_fraction','max'),min_train_fraction=('train_fraction','min'),max_train_fraction=('train_fraction','max')).reset_index()
s['mean_range']=s.mean_max-s.mean_min
s['sd_range']=s.sd_max-s.sd_min
s['size_imbalance']=s.n_max-s.n_min
s.to_csv(out/'summary.csv',index=False)
(out/'provenance.json').write_text(json.dumps(dict(sklearn=sklearn.__version__,numpy=np.__version__,pandas=pd.__version__,commit='a11a8b842f813eff9989c5a009e25bb6f810ee42',method='GroupKFold default; development only; no fitting'),indent=2))
print(s.to_string(index=False))
