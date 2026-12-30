import pathlib,json,time,traceback,inspect,os
import numpy as np,pandas as pd
from rdkit import Chem
from sklearn.model_selection import GroupKFold,cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR
from sklearn.ensemble import RandomForestRegressor,ExtraTreesRegressor
from sklearn.metrics import r2_score,mean_squared_error,mean_absolute_error
from xgboost import XGBRegressor
import skfp.fingerprints as fp
import sys
t=sys.argv[1]; root=pathlib.Path('baseline'); out=pathlib.Path('results');out.mkdir(exist_ok=True)
d=pd.read_csv(root/'files'/f'{t}_provisional_model_ready.csv'); h=pd.read_csv(root/'CDK_pilot_results'/f'{t}_test_predictions.csv')
assert d.SMILES.is_unique and h.SMILES.is_unique
tr=d[~d.SMILES.isin(h.SMILES)].reset_index(drop=True)
assert len(tr)=={'CDK2':1653,'CDK4':1074,'CDK6':660}[t]
assert np.allclose(d.set_index('SMILES').loc[h.SMILES].pIC50,h.observed)
g=tr.scaffold.fillna('').astype(str);assert not set(g)&set(d[d.SMILES.isin(h.SMILES)].scaffold.fillna('').astype(str))
y=tr.pIC50.to_numpy();s=tr.SMILES.tolist();folds=list(GroupKFold(4).split(s,y,g))
rows=[]; errors=[]
def save():
 pd.DataFrame(rows).to_csv(out/f'{t}_metrics.csv',index=False)
 pd.DataFrame(errors).to_csv(out/f'{t}_errors.csv',index=False)
def evaluate(name,X,seconds):
 X=np.asarray(X.toarray() if hasattr(X,'toarray') else X,dtype=np.float32);assert X.ndim==2 and len(X)==len(y)
 X[~np.isfinite(X)]=np.nan
 for alg,cls in [('SVR',SVR),('RF',RandomForestRegressor),('ET',ExtraTreesRegressor),('XGB',XGBRegressor)]:
  try:
   par=json.loads((root/'CDK_FINAL_VALIDATION'/'outputs'/t/alg/'best_params.json').read_text())['params']
   if alg!='SVR':par.update(random_state=2024,n_jobs=2)
   model=make_pipeline(SimpleImputer(strategy='median',keep_empty_features=True),StandardScaler() if alg=='SVR' else 'passthrough',cls(**par))
   start=time.monotonic();pred=cross_val_predict(model,X,y,cv=folds,n_jobs=1)
   rows.append(dict(target=t,representation=name,algorithm=alg,R2=r2_score(y,pred),RMSE=mean_squared_error(y,pred)**.5,MAE=mean_absolute_error(y,pred),dimensions=X.shape[1],feature_seconds=seconds,fit_seconds=time.monotonic()-start))
  except Exception as e:errors.append(dict(representation=name,algorithm=alg,error=repr(e)))
  save()
names=['AtomPairFingerprint','AvalonFingerprint','BCUT2DFingerprint','E3FPFingerprint','ECFPFingerprint','EStateFingerprint','ErGFingerprint','FCFPFingerprint','FunctionalGroupsFingerprint','GhoseCrippenFingerprint','KlekotaRothFingerprint','LaggnerFingerprint','LayeredFingerprint','LingoFingerprint','MACCSFingerprint','MAPFingerprint','MHFPFingerprint','MQNFingerprint','MordredFingerprint','PatternFingerprint','PharmacophoreFingerprint','PhysiochemicalPropertiesFingerprint','PubChemFingerprint','RDKitFingerprint','SECFPFingerprint','TopologicalTorsionFingerprint','VSAFingerprint','AutocorrFingerprint','GETAWAYFingerprint','WHIMFingerprint','USRFingerprint','USRCATFingerprint']
for name in names:
 configs=[{}]
 if name in ['ECFPFingerprint','FCFPFingerprint']:configs=[dict(radius=r,fp_size=2048,count_simulation=c) for r in [1,2,3,4] for c in [False,True]]
 for kw in configs:
  label=name+str(kw)
  try:
   cls=getattr(fp,name);start=time.monotonic()
   obj=cls(**kw);X=obj.transform(s);evaluate(label,X,time.monotonic()-start)
  except Exception as e:errors.append(dict(representation=label,error=repr(e)));save()
print('Completed',len(rows),'metrics',len(errors),'errors',flush=True)
assert rows
