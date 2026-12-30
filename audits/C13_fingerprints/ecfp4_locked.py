import pathlib,json,sys,hashlib
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sklearn.model_selection import GroupShuffleSplit, GroupKFold
from sklearn.svm import SVR
from sklearn.ensemble import ExtraTreesRegressor,RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score,mean_squared_error,mean_absolute_error
from xgboost import XGBRegressor
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors
t=sys.argv[1]; root=pathlib.Path('baseline');out=pathlib.Path('ecfp4_locked_output');out.mkdir(exist_ok=True)
d=pd.read_csv(root/'files'/f'{t}_provisional_model_ready.csv');h=pd.read_csv(root/'CDK_pilot_results'/f'{t}_test_predictions.csv')
tr=d[~d.SMILES.isin(h.SMILES)].reset_index(drop=True)
assert len(tr)=={'CDK2':1653,'CDK4':1074,'CDK6':660}[t]
assert np.allclose(d.set_index('SMILES').loc[h.SMILES].pIC50,h.observed)
g=tr.scaffold.fillna('').astype(str);assert not set(g)&set(d[d.SMILES.isin(h.SMILES)].scaffold.fillna('').astype(str))
y=tr.pIC50.to_numpy();s=tr.SMILES.tolist()
splits=list(GroupShuffleSplit(n_splits=10,test_size=.2,random_state=2024).split(s,y,g))
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
E=np.stack([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(v)) for v in s])

reps={'ECFP4':E}
errors={}
blocks={'ECFP4':['ECFP4']}
rows=[]
assignments=[]
lock=pathlib.Path('audits/C13_fingerprints/locked_folds')
manifest=json.loads((lock/'manifest.json').read_text())[t]
for p,key in [(lock/f'{t}.csv','assignment_sha256'),(root/'files'/f'{t}_provisional_model_ready.csv','dataset_sha256'),(root/'CDK_pilot_results'/f'{t}_test_predictions.csv','holdout_sha256')]:
 assert hashlib.sha256(p.read_bytes()).hexdigest()==manifest[key]
a=pd.read_csv(lock/f'{t}.csv')
def locked(k):
 b=a[a.k==k];assert len(b)==len(tr) and b.SMILES.is_unique and set(b.SMILES)==set(s)
 folds=tr.SMILES.map(b.set_index('SMILES').fold).to_numpy()
 return [(np.flatnonzero(folds!=j),np.flatnonzero(folds==j)) for j in range(1,k+1)]
(out/'manifest.json').write_text(json.dumps(manifest,indent=2))
for protocol,partitions in [(f'{k}_fold',locked(k)) for k in range(3,11)]:
 for k,(i,j) in enumerate(partitions):
  assert not set(g.iloc[i])&set(g.iloc[j])
  assignments.extend(dict(protocol=protocol,fold=k+1,SMILES=s[idx],role=role) for role,indices in [('train',i),('validation',j)] for idx in indices)
  for name,keys in blocks.items():
   raw=[];scaled=[]
   for key in keys:
    a=np.where(np.isfinite(reps[key]),reps[key],np.nan)
    imp=SimpleImputer(strategy='median',keep_empty_features=True)
    x=imp.fit_transform(a[i]);z=imp.transform(a[j]);raw.append((x,z))
    if key!='ECFP4':
     sc=StandardScaler();x=sc.fit_transform(x);z=sc.transform(z)
    scaled.append((x,z))
   x,z=[np.concatenate([b[q] for b in raw],axis=1) for q in (0,1)]
   for alg,cls in [('SVR',SVR),('ET',ExtraTreesRegressor),('RF',RandomForestRegressor),('XGB',XGBRegressor)]:
    par=json.loads((pathlib.Path('archive')/'CDK_BASELINE_AD/analysis_v2/outputs'/t/alg/'run_config.json').read_text())['baseline_params']
    xx,zz=x,z
    if alg=='SVR' and name!='ECFP4':
     xx,zz=[np.concatenate([b[q] for b in scaled],axis=1) for q in (0,1)];par['gamma']='scale'
    if alg!='SVR':par['n_jobs']=2
    if alg=='XGB':par['missing']=np.nan
    model=cls(**par);model.fit(xx,y[i]);p=model.predict(zz)
    rows.append(dict(protocol=protocol,fold=k+1,representation=name,algorithm=alg,R2=r2_score(y[j],p),RMSE=mean_squared_error(y[j],p)**.5,MAE=mean_absolute_error(y[j],p)))
  pd.DataFrame(rows).to_csv(out/'fold_metrics.csv',index=False)
  print(protocol,k+1,flush=True)
assert len(rows)==208
pd.DataFrame(assignments).to_csv(out/'fold_assignments.csv',index=False)
df=pd.DataFrame(rows);summary=df.groupby(['protocol','representation','algorithm'])[['R2','RMSE','MAE']].agg(['mean','std']);summary.columns=['_'.join(c) for c in summary.columns];summary.to_csv(out/'summary.csv');print(summary.to_string())
if errors: sys.exit(2)
