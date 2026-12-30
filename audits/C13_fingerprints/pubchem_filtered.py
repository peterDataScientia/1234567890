import pathlib,json,sys
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sklearn.model_selection import GroupShuffleSplit
from sklearn.svm import SVR
from sklearn.ensemble import ExtraTreesRegressor,RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score,mean_squared_error,mean_absolute_error
from xgboost import XGBRegressor
from skfp.fingerprints import PubChemFingerprint
from sklearn.feature_selection import VarianceThreshold
t=sys.argv[1]; root=pathlib.Path('baseline');out=pathlib.Path('results');out.mkdir(exist_ok=True)
d=pd.read_csv(root/'files'/f'{t}_provisional_model_ready.csv');h=pd.read_csv(root/'CDK_pilot_results'/f'{t}_test_predictions.csv')
tr=d[~d.SMILES.isin(h.SMILES)].reset_index(drop=True)
assert len(tr)=={'CDK2':1653,'CDK4':1074,'CDK6':660}[t]
assert np.allclose(d.set_index('SMILES').loc[h.SMILES].pIC50,h.observed)
g=tr.scaffold.fillna('').astype(str);assert not set(g)&set(d[d.SMILES.isin(h.SMILES)].scaffold.fillna('').astype(str))
y=tr.pIC50.to_numpy();s=tr.SMILES.tolist()
splits=list(GroupShuffleSplit(n_splits=20,test_size=.2,random_state=2024).split(s,y,g))
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
E=np.stack([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(v)) for v in s])
P=np.asarray(PubChemFingerprint().transform(s),dtype=float)
assert P.shape==(len(s),881)
rows=[]
for alg,cls in [('SVR',SVR),('ET',ExtraTreesRegressor),('RF',RandomForestRegressor),('XGB',XGBRegressor)]:
 cfg=json.loads((pathlib.Path('archive')/'CDK_BASELINE_AD/analysis_v2/outputs'/t/alg/'run_config.json').read_text())
 par=cfg['baseline_params'];assert cfg['n_train']==len(y)
 if alg!='SVR':par['n_jobs']=2
 if alg=='XGB':par['missing']=np.nan
 for k,(i,j) in enumerate(splits):
  assert not set(g.iloc[i])&set(g.iloc[j])
  vt=VarianceThreshold(.01);a=vt.fit_transform(P[i]);b=vt.transform(P[j])
  c=np.corrcoef(a,rowvar=False);keep=[]
  for q in range(a.shape[1]):
   if not any(abs(c[q,k])>=.95 for k in keep):keep.append(q)
  blocks={'E':(E[i],E[j]),'P':(P[i],P[j]),'F':(a[:,keep],b[:,keep])}
  for name in ['E','P','F','EF']:
   x=np.concatenate([blocks[b][0] for b in name],axis=1);z=np.concatenate([blocks[b][1] for b in name],axis=1)
   model=cls(**par);model.fit(x,y[i]);p=model.predict(z)
   rows.append(dict(target=t,algorithm=alg,representation=name,repeat=k+1,R2=r2_score(y[j],p),RMSE=mean_squared_error(y[j],p)**.5,MAE=mean_absolute_error(y[j],p),n_train=len(i),n_val=len(j),n_features=x.shape[1],pubchem_after_variance=a.shape[1],pubchem_after_correlation=len(keep)))
  pd.DataFrame(rows).to_csv(out/f'{t}_repeats.csv',index=False)
  print(t,alg,k+1,flush=True)
assert len(rows)==320
df=pd.DataFrame(rows);summary=df.groupby(['target','algorithm','representation'])[['R2','RMSE','MAE']].agg(['mean','std']);summary.columns=['_'.join(c) for c in summary.columns];summary.reset_index().to_csv(out/f'{t}_summary.csv',index=False)
print(summary.to_string())
