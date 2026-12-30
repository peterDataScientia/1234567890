import pathlib,hashlib,json
import pandas as pd,numpy as np
from sklearn.model_selection import GroupKFold
from sklearn.svm import SVR
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sklearn.metrics import r2_score
out=pathlib.Path('audit_output');out.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
sources={'four':('old4','four_fold',4),'five':('old5','five_fold',5),'multi4':('multi','4_fold',4),'multi5':('multi','5_fold',5)}
dpath=pathlib.Path('baseline/files/CDK6_provisional_model_ready.csv');hpath=pathlib.Path('baseline/CDK_pilot_results/CDK6_test_predictions.csv')
d=pd.read_csv(dpath);h=pd.read_csv(hpath);tr=d[~d.SMILES.isin(h.SMILES)].reset_index(drop=True);g=tr.scaffold.fillna('').astype(str);y=tr.pIC50.to_numpy();s=tr.SMILES.tolist()
assert len(tr)==660 and not set(g)&set(d[d.SMILES.isin(h.SMILES)].scaffold.fillna('').astype(str))
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048);X=np.stack([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(v)) for v in s]);par=json.loads(pathlib.Path('archive/CDK_BASELINE_AD/analysis_v2/outputs/CDK6/SVR/run_config.json').read_text())['baseline_params']
report={'input_hashes':{str(p):sha(p) for p in [dpath,hpath]},'sources':{},'comparisons':{}}
sets={}
for label,(folder,protocol,k) in sources.items():
 p=pathlib.Path(folder);a=pd.read_csv(p/'fold_assignments.csv');a=a[a.protocol==protocol].copy();sets[label]=[set(a[(a.fold==i)&(a.role=='validation')].SMILES) for i in range(1,k+1)]
 old=pd.read_csv(p/'fold_metrics.csv');old=old[(old.protocol==protocol)&(old.algorithm=='SVR')].sort_values('fold')
 scores=[]
 for i,vs in enumerate(sets[label],1):
  j=np.flatnonzero(tr.SMILES.isin(vs));ii=np.flatnonzero(~tr.SMILES.isin(vs));assert len(j)==len(vs) and not set(g.iloc[ii])&set(g.iloc[j])
  model=SVR(**par).fit(X[ii],y[ii]);scores.append(r2_score(y[j],model.predict(X[j])))
 assert len(set.union(*sets[label]))==660 and sum(map(len,sets[label]))==660
 report['sources'][label]={'assignment_sha':sha(p/'fold_assignments.csv'),'environment_sha':sha(p/'environment.txt'),'old_scores':old.R2.tolist(),'replay_scores':scores,'max_abs_difference':float(np.max(np.abs(old.R2.to_numpy()-scores)))}
 a.to_csv(out/f'{label}_assignments.csv',index=False)
for a,b in [('four','multi4'),('five','multi5')]:
 report['comparisons'][a+'_'+b]={'same_membership_ignoring_fold_labels':{frozenset(v) for v in sets[a]}=={frozenset(v) for v in sets[b]},'environment_only_first':sorted(set(pathlib.Path(sources[a][0]+'/environment.txt').read_text().splitlines())-set(pathlib.Path(sources[b][0]+'/environment.txt').read_text().splitlines())),'environment_only_second':sorted(set(pathlib.Path(sources[b][0]+'/environment.txt').read_text().splitlines())-set(pathlib.Path(sources[a][0]+'/environment.txt').read_text().splitlines()))}
(out/'report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
