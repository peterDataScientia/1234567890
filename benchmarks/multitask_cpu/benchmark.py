"""Bounded, development-only seven-target CPU MLP feasibility benchmark."""
import csv, hashlib, json, os, platform, resource, subprocess, time
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
import rdkit
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
import sklearn
from sklearn.model_selection import GroupShuffleSplit
import torch
from torch import nn

START=time.perf_counter()
SEED=2026
BITS=8192
EPOCHS=12
BATCH=128
TARGETS=['CDK2','CDK4','CDK6','PIK3CA','PIK3CB','PIK3CG','PIK3CD']
LOCK=Path('results/seven_target_locked')
ORIG=Path('original_msc')
OUT=Path('benchmark_output')
OUT.mkdir(exist_ok=True)
torch.set_num_threads(2)
torch.set_num_interop_threads(1)
torch.manual_seed(SEED)
torch.use_deterministic_algorithms(True)
rng=np.random.default_rng(SEED)
hashes={}
def digest(p):
    h=hashlib.sha256(p.read_bytes()).hexdigest()
    hashes[str(p)]=h
    return h
def read_json(p):
    digest(p)
    return json.loads(p.read_text())
manifest=read_json(LOCK/'manifest.json')
original_audit=read_json(Path('results/original_msc_dataset_audit/report.json'))
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=BITS,includeChirality=True)
@lru_cache(None)
def canonical(s):
    m=Chem.MolFromSmiles(str(s))
    assert m is not None, s
    return Chem.MolToSmiles(m,isomericSmiles=True)
@lru_cache(None)
def keys(s):
    m=Chem.MolFromSmiles(s)
    return (MurckoScaffold.MurckoScaffoldSmiles(mol=m) or '[acyclic]',
            Chem.MolToSmiles(m,isomericSmiles=False),
            gen.GetFingerprint(m).ToBitString())
reserved=set()
candidate={}
counts={}
# Reserve identities from ALL seven-target locked test and quarantine sets.
# Do not access their activity labels.
for g in TARGETS:
    p=LOCK/(g+'_split.csv')
    assert digest(p)==manifest[p.name]
    d=pd.read_csv(p)
    assert set(d.locked_split)<= {'train','test','quarantine'}
    reserved.update(canonical(s) for s in d.loc[d.locked_split!='train','parent_smiles'])
# CDKs: original MSc source (pinned commit) and original holdout identities.
for g in TARGETS[:3]:
    p=ORIG/'files'/(g+'_provisional_model_ready.csv')
    h=ORIG/'CDK_pilot_results'/(g+'_test_predictions.csv')
    assert digest(p)==original_audit[g]['sha256']
    digest(h)
    d=pd.read_csv(p)
    # Only read the SMILES column of historical holdout.
    test={canonical(s) for s in pd.read_csv(h,usecols=['SMILES']).SMILES}
    smiles=d.SMILES.map(canonical)
    assert smiles.is_unique and test<=set(smiles)
    assert len(test)==original_audit[g]['holdout_unique']
    reserved.update(test)
    eligible=~smiles.isin(test)
    candidate[g]=dict(zip(smiles[eligible],d.loc[eligible,'pIC50'].astype(float)))
    counts[g]={'source':'original MSc','source_labels':len(d),'source_train_labels':len(candidate[g]),'original_holdout':len(test)}
# PI3Ks: verified locked TRAIN rows only. Never evaluate locked holdout.
for g in TARGETS[3:]:
    p=LOCK/(g+'_features.npz')
    assert digest(p)==manifest[p.name]
    with np.load(p,allow_pickle=False) as d:
        tr=d['split']=='train'
        sm=[canonical(s) for s in d['smiles'][tr]]
        assert len(set(sm))==len(sm)
        candidate[g]=dict(zip(sm,d['y'][tr].astype(float)))
        counts[g]={'source':'seven-target locked','source_labels':len(tr),'source_train_labels':int(tr.sum()),'reserved_labels':int((~tr).sum())}
for g in TARGETS:
    assert np.isfinite(list(candidate[g].values())).all()
# Global connected components including all reserved identities. Union by
# Murcko scaffold, non-stereo molecular connectivity, or exact chiral ECFP4.
all_sm=sorted(set().union(reserved,*[set(x) for x in candidate.values()]))
parent={s:s for s in all_sm}
def root(s):
    while parent[s]!=s:
        parent[s]=parent[parent[s]]
        s=parent[s]
    return s
seen={}
for s in all_sm:
    for j,k in enumerate(keys(s)):
        key=(j,k)
        if key in seen:
            a,b=root(s),root(seen[key])
            if a!=b: parent[max(a,b)]=min(a,b)
        else: seen[key]=s
blocked={root(s) for s in reserved}
smiles=sorted(s for s in set().union(*[set(x) for x in candidate.values()]) if root(s) not in blocked)
groups=np.array([root(s) for s in smiles])
Y=np.full((len(smiles),len(TARGETS)),np.nan,dtype=np.float32)
index={s:i for i,s in enumerate(smiles)}
for j,g in enumerate(TARGETS):
    for s,y in candidate[g].items():
        if s in index: Y[index[s],j]=y
    counts[g]['eligible_labels']=int(np.isfinite(Y[:,j]).sum())
    counts[g]['excluded_to_protect_holdouts']=len(candidate[g])-counts[g]['eligible_labels']
assert len(smiles)>100 and not set(smiles)&reserved and not set(groups)&blocked
assert np.isfinite(Y).any(axis=1).all()
# Fixed global group split, independent of biological labels.
tr,va=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=SEED).split(smiles,groups=groups))
assert not set(groups[tr])&set(groups[va])
for j,g in enumerate(TARGETS):
    counts[g]['train_labels']=int(np.isfinite(Y[tr,j]).sum())
    counts[g]['validation_labels']=int(np.isfinite(Y[va,j]).sum())
    assert min(counts[g]['train_labels'],counts[g]['validation_labels'])>=10,(g,counts[g])
# Keep bit matrix uint8; convert only minibatches.
X=np.stack([np.frombuffer(keys(s)[2].encode(),dtype=np.uint8)-48 for s in smiles])
assert X.shape==(len(smiles),BITS)
mu=np.nanmean(Y[tr],axis=0)
std=np.nanstd(Y[tr],axis=0)
assert np.all(std>0)
Z=(Y-mu)/std
model=nn.Sequential(nn.Linear(BITS,256),nn.ReLU(),nn.Dropout(.1),nn.Linear(256,128),nn.ReLU(),nn.Linear(128,len(TARGETS)))
params=sum(p.numel() for p in model.parameters() if p.requires_grad)
opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.0001)
def batch_x(ids): return torch.from_numpy(X[ids]).float()
def masked_mse(pred,y):
    mask=torch.isfinite(y)
    return (pred[mask]-y[mask]).square().mean()
history=[]
prep_seconds=time.perf_counter()-START
start_train=time.perf_counter()
for ep in range(EPOCHS):
    model.train()
    ids=rng.permutation(tr)
    total=0.; n=0
    for i in range(0,len(ids),BATCH):
        b=ids[i:i+BATCH]
        y=torch.from_numpy(Z[b])
        opt.zero_grad(set_to_none=True)
        loss=masked_mse(model(batch_x(b)),y)
        assert torch.isfinite(loss)
        loss.backward()
        opt.step()
        k=int(torch.isfinite(y).sum())
        total+=float(loss.detach())*k;n+=k
    history.append({'epoch':ep+1,'train_masked_normalized_mse':total/n})
    print(history[-1],flush=True)
training_seconds=time.perf_counter()-start_train
model.eval()
with torch.no_grad():
    pred=np.concatenate([model(batch_x(va[i:i+BATCH])).numpy() for i in range(0,len(va),BATCH)])*std+mu
assert np.isfinite(pred).all()
metrics=[]
for j,g in enumerate(TARGETS):
    m=np.isfinite(Y[va,j])
    a=Y[va,j][m].astype(float);p=pred[m,j].astype(float)
    err=p-a
    sst=np.sum((a-a.mean())**2)
    metrics.append(dict(target=g,n_train=counts[g]['train_labels'],n_validation=len(a),RMSE=float(np.sqrt(np.mean(err**2))),MAE=float(np.mean(abs(err))),R2=float(1-np.sum(err**2)/sst) if sst>0 else None,mean_baseline_RMSE=float(np.sqrt(np.mean((a-mu[j])**2)))))
pd.DataFrame(metrics).to_csv(OUT/'validation_metrics.csv',index=False)
pd.DataFrame(history).to_csv(OUT/'training_history.csv',index=False)
split=np.full(len(smiles),'development_validation',dtype=object);split[tr]='development_train'
pd.DataFrame({'SMILES':smiles,'component':groups,'partition':split}).to_csv(OUT/'development_split.csv',index=False)
pd.DataFrame({'SMILES':np.array(smiles)[va],**{g+'_observed':Y[va,j] for j,g in enumerate(TARGETS)},**{g+'_pred':pred[:,j] for j,g in enumerate(TARGETS)}}).to_csv(OUT/'development_validation_predictions.csv',index=False)
torch.save({'state_dict':model.state_dict(),'targets':TARGETS,'mean':torch.from_numpy(mu),'std':torch.from_numpy(std),'bits':BITS},OUT/'model.pt')
summary=dict(status='success',purpose='CPU feasibility only; not final model comparison',input_commit=os.environ.get('GITHUB_SHA'),original_commit=subprocess.check_output(['git','-C',str(ORIG),'rev-parse','HEAD'],text=True).strip(),input_sha256=hashes,targets=counts,unique_eligible_molecules=len(smiles),observed_labels=int(np.isfinite(Y).sum()),missing_labels=int(np.isnan(Y).sum()),molecules_train=len(tr),molecules_validation=len(va),reserved_unique_molecules=len(reserved),global_components=len(set(groups)),train_components=len(set(groups[tr])),validation_components=len(set(groups[va])),reserved_component_overlap=0,train_validation_component_overlap=0,locked_holdout_evaluated=False,parameters=params,architecture=[BITS,256,128,7],fingerprint='chiral Morgan radius 2 bit vector',epochs=EPOCHS,batch_size=BATCH,learning_rate=.001,weight_decay=.0001,seed=SEED,threads=2,preparation_seconds=prep_seconds,training_seconds=training_seconds,total_seconds=time.perf_counter()-START,peak_process_ram_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,cpu_count=os.cpu_count(),python=platform.python_version(),torch=torch.__version__,numpy=np.__version__,pandas=pd.__version__,rdkit=rdkit.__version__,sklearn=sklearn.__version__,metrics=metrics)
(OUT/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
print(json.dumps(summary,indent=2,allow_nan=False),flush=True)
