import pathlib,hashlib,json
import pandas as pd
out=pathlib.Path('locked_folds');out.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest={}
for t,n in [('CDK2',1653),('CDK4',1074),('CDK6',660)]:
 p=pathlib.Path(f'baseline/files/{t}_provisional_model_ready.csv');h=pathlib.Path(f'baseline/CDK_pilot_results/{t}_test_predictions.csv')
 d=pd.read_csv(p);hold=pd.read_csv(h);tr=d[~d.SMILES.isin(hold.SMILES)].copy();tr['group']=tr.scaffold.fillna('').astype(str)
 assert len(tr)==n and tr.SMILES.is_unique and not set(tr.group)&set(d[d.SMILES.isin(hold.SMILES)].scaffold.fillna('').astype(str))
 counts=tr.groupby('group').size().to_dict();rows=[]
 for k in range(3,11):
  loads=[0]*k;mapping={}
  for g in sorted(counts,key=lambda g:(-counts[g],g)):
   i=min(range(k),key=lambda i:(loads[i],i));mapping[g]=i+1;loads[i]+=counts[g]
  a=tr[['SMILES','group']].copy();a['fold']=a.group.map(mapping);a['k']=k
  assert a.groupby('group').fold.nunique().max()==1 and a.fold.nunique()==k
  rows.append(a)
 f=out/f'{t}.csv';pd.concat(rows).sort_values(['k','SMILES']).to_csv(f,index=False)
 manifest[t]={'dataset_sha256':sha(p),'holdout_sha256':sha(h),'assignment_sha256':sha(f),'n':n}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True));print(json.dumps(manifest,indent=2))
