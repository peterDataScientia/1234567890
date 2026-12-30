import pathlib,json,sys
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
t=sys.argv[1]; root=pathlib.Path('baseline');out=pathlib.Path('hybrid_novel_cdk6_output');out.mkdir(exist_ok=True)
d=pd.read_csv(root/'files'/f'{t}_provisional_model_ready.csv');h=pd.read_csv(root/'CDK_pilot_results'/f'{t}_test_predictions.csv')
tr=d[~d.SMILES.isin(h.SMILES)].reset_index(drop=True)
assert len(tr)=={'CDK2':1653,'CDK4':1074,'CDK6':660}[t]
assert np.allclose(d.set_index('SMILES').loc[h.SMILES].pIC50,h.observed)
g=tr.scaffold.fillna('').astype(str);assert not set(g)&set(d[d.SMILES.isin(h.SMILES)].scaffold.fillna('').astype(str))
y=tr.pIC50.to_numpy();s=tr.SMILES.tolist()
splits=list(GroupShuffleSplit(n_splits=20,test_size=.2,random_state=2024).split(s,y,g))
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
E=np.stack([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(v)) for v in s])

from rdkit.Chem import rdReducedGraphs
import traceback
reps={'ECFP4':E}
errors={}
for name in ['MAP4','ErG','ChemBERTa']:
 try:
  if name=='ErG':
   a=np.stack([rdReducedGraphs.GetErGFingerprint(Chem.MolFromSmiles(v)) for v in s])
  elif name=='CATS2D':
   from rdkit.Chem import ChemicalFeatures
   from rdkit import RDConfig
   from itertools import combinations_with_replacement
   factory=ChemicalFeatures.BuildFeatureFactory(str(pathlib.Path(RDConfig.RDDataDir)/'BaseFeatures.fdef'))
   families=['Donor','Acceptor','PosIonizable','NegIonizable','Hydrophobe']
   pairs=list(combinations_with_replacement(range(5),2));vectors=[]
   for v in s:
    mol=Chem.MolFromSmiles(v);dm=Chem.GetDistanceMatrix(mol);labels=[set() for _ in families]
    for feat in factory.GetFeaturesForMol(mol):
     if feat.GetFamily() in families:labels[families.index(feat.GetFamily())].update(feat.GetAtomIds())
    vec=np.zeros((15,10))
    for k,(u,w) in enumerate(pairs):
     for i in labels[u]:
      for j in labels[w]:
       if u==w and j<i:continue
       d=int(dm[i,j])
       if d<10:vec[k,d]+=1
    vectors.append(vec.ravel())
   a=np.stack(vectors)
  elif name=='MAP4':
   from skfp import fingerprints
   cls=getattr(fingerprints,{'MAP4':'MAPFingerprint','CATS2D':'CATSFingerprint'}[name])
   a=np.asarray(cls().transform(s))
  else:
   import torch
   from transformers import AutoTokenizer,AutoModel
   model_id='DeepChem/ChemBERTa-77M-MLM'
   tok=AutoTokenizer.from_pretrained(model_id);net=AutoModel.from_pretrained(model_id,use_safetensors=True).eval()
   torch.set_num_threads(2);parts=[]
   with torch.no_grad():
    for start in range(0,len(s),16):
     batch=tok(s[start:start+16],padding=True,truncation=True,max_length=512,return_tensors='pt')
     z=net(**batch).last_hidden_state;m=batch['attention_mask'].unsqueeze(-1)
     parts.append(((z*m).sum(1)/m.sum(1)).numpy())
   a=np.concatenate(parts)
  assert a.ndim==2 and a.shape[0]==len(s)
  reps['CATS_like_RDKit' if name=='CATS2D' else name]=a.astype(float);print(name,a.shape,flush=True)
 except Exception:
  errors[name]=traceback.format_exc();print(errors[name],flush=True)
(out/'representation_status.json').write_text(json.dumps({'shapes':{k:list(v.shape) for k,v in reps.items()},'errors':errors},indent=2))
assert not errors, errors
blocks={'ECFP4':['ECFP4'],'ECFP4_MAP4':['ECFP4','MAP4'],'ECFP4_ChemBERTa':['ECFP4','ChemBERTa'],'ECFP4_ErG':['ECFP4','ErG'],'ECFP4_MAP4_ChemBERTa':['ECFP4','MAP4','ChemBERTa']}
rows=[]
assignments=[]
for protocol,partitions in [('four_fold',list(GroupKFold(4).split(s,y,g))),('repeated',splits)]:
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
assert len(rows)==480
pd.DataFrame(assignments).to_csv(out/'fold_assignments.csv',index=False)
df=pd.DataFrame(rows);summary=df.groupby(['protocol','representation','algorithm'])[['R2','RMSE','MAE']].agg(['mean','std']);summary.columns=['_'.join(c) for c in summary.columns];summary.to_csv(out/'summary.csv');print(summary.to_string())
if errors: sys.exit(2)
