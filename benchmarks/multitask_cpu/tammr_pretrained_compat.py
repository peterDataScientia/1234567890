from pathlib import Path
src=Path('benchmarks/multitask_cpu/benchmark.py').read_text()
exec(compile(src.split('mu=np.nanmean(Y[tr],axis=0)')[0],'audited_preparation','exec'))
from sklearn.model_selection import GroupKFold
from sklearn.svm import SVR
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.metrics.pairwise import rbf_kernel
from scipy.optimize import minimize
from rdkit.Chem import Descriptors, MACCSkeys
from rdkit.Chem import rdReducedGraphs
out=Path('tammr_pretrained_output');out.mkdir(exist_ok=True)
mols=[Chem.MolFromSmiles(s) for s in smiles]
F={}
for name,g,count in [('ECFP4',rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True),False),('ECFP6_count',rdFingerprintGenerator.GetMorganGenerator(radius=3,fpSize=2048,includeChirality=True),True),('atom_pair',rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048,includeChirality=True),True)]:
    F[name]=np.stack([g.GetCountFingerprintAsNumPy(m) if count else g.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
F['MACCS']=np.stack([np.array(MACCSkeys.GenMACCSKeys(m)) for m in mols]).astype(np.float32)
F['ErG']=np.stack([rdReducedGraphs.GetErGFingerprint(m) for m in mols]).astype(np.float32)
# Frozen pretrained embeddings, no activity labels used.
from transformers import AutoTokenizer, AutoModel
from huggingface_hub import model_info
model_revisions={}
for name,model_id in [('MolFormer','ibm-research/MoLFormer-XL-both-10pct'),('ChemBERTa','DeepChem/ChemBERTa-77M-MLM')]:
    revision=model_info(model_id,revision='compat-v4' if name=='MolFormer' else 'main').sha
    model_revisions[model_id]=revision
    tok=AutoTokenizer.from_pretrained(model_id,revision=revision,trust_remote_code=True)
    model=AutoModel.from_pretrained(model_id,revision=revision,trust_remote_code=True,**({'deterministic_eval':True} if name=='MolFormer' else {})).eval()
    chunks=[]
    with torch.no_grad():
        for start in range(0,len(smiles),16):
            seq=list(smiles[start:start+16])
            inputs=tok(seq,padding=True,truncation=False,return_tensors='pt')
            if inputs['input_ids'].shape[1]>512: raise ValueError('Sequence exceeds bounded 512-token pilot')
            outputs=model(**inputs)
            h=outputs.last_hidden_state
            mask=inputs['attention_mask'].unsqueeze(-1)
            z=outputs.pooler_output if name=='MolFormer' else (h*mask).sum(1)/mask.sum(1).clamp_min(1)
            assert torch.isfinite(z).all()
            chunks.append(torch.nn.functional.normalize(z,dim=1).numpy())
    F[name]=np.concatenate(chunks).astype(np.float32)
    del model,tok
    print(name,F[name].shape,flush=True)
names=['MolWt','MolLogP','TPSA','NumHDonors','NumHAcceptors','NumRotatableBonds','RingCount','FractionCSP3','HeavyAtomCount','NumAromaticRings','LabuteASA','BertzCT']
D=np.array([[getattr(Descriptors,n)(m) for n in names] for m in mols],dtype=np.float32);D[~np.isfinite(D)]=np.nan
views=list(F)+['RDKit']
def kernels(a,b):
    ks=[];kt=[]
    for name,f in F.items():
        x=f[a];z=f[b];xx=(x*x).sum(1);zz=(z*z).sum(1)
        q=x@x.T;r=z@x.T
        if name in ['MolFormer','ChemBERTa']:
            ks.append(np.exp(-np.maximum(2-2*q,0)));kt.append(np.exp(-np.maximum(2-2*r,0)));continue
        ks.append(q/np.maximum(xx[:,None]+xx[None,:]-q,1e-8))
        kt.append(r/np.maximum(zz[:,None]+xx[None,:]-r,1e-8))
    imp=SimpleImputer(strategy='median').fit(D[a]);sc=StandardScaler().fit(imp.transform(D[a]))
    x=sc.transform(imp.transform(D[a]));z=sc.transform(imp.transform(D[b]))
    ks.append(rbf_kernel(x,gamma=1/x.shape[1]));kt.append(rbf_kernel(z,x,gamma=1/x.shape[1]))
    return ks,kt
def mix(k,w):
    result=np.zeros_like(k[0])
    for v,p in zip(k,w):result+=v*p
    return result
rows=[];weights=[];preds=[]
for fold,(tr,te) in enumerate(GroupKFold(5).split(X,groups=groups)):
    assert not set(groups[tr])&set(groups[te])
    for j,g in enumerate(TARGETS):
        a=tr[np.isfinite(Y[tr,j])];b=te[np.isfinite(Y[te,j])]
        y=Y[a,j];actual=Y[b,j]
        K,T=kernels(a,b)
        # Inner OOF predictions for each view, C and epsilon. Descriptor scaling is inner-fit only.
        options=[(c,e) for c in [1.,10.,30.] for e in [.05,.15]]
        oof=np.zeros((len(a),len(views),len(options)))
        for u,v in GroupKFold(3).split(a,groups=groups[a]):
            kk,tt=kernels(a[u],a[v])
            for h in range(len(views)):
                for l,(c,e) in enumerate(options):
                    oof[v,h,l]=SVR(kernel='precomputed',C=c,epsilon=e).fit(kk[h],y[u]).predict(tt[h])
        # Select per-view hyperparameters on inner OOF only.
        best=np.argmin(((oof-y[:,None,None])**2).mean(0),axis=1)
        P=oof[:,np.arange(len(views)),best]
        final=[]
        for h,l in enumerate(best):
            c,e=options[l];final.append(SVR(kernel='precomputed',C=c,epsilon=e).fit(K[h],y).predict(T[h]))
        final=np.stack(final,axis=1)
        for mode,idx in [('uniform',list(range(len(views)))),('adaptive',list(range(len(views)))),('adaptive_handcrafted',[i for i,n in enumerate(views) if n not in ['MolFormer','ChemBERTa']]),('adaptive_pretrained',[i for i,n in enumerate(views) if n in ['MolFormer','ChemBERTa']])]:
            w=np.ones(len(idx))/len(idx)
            if mode!='uniform':
                res=minimize(lambda z:np.mean((P[:,idx]@z-y)**2)+.01*np.sum(z*z),w,bounds=[(0,1)]*len(idx),constraints=[{'type':'eq','fun':lambda z:z.sum()-1}],method='SLSQP')
                assert res.success,res.message
                w=res.x
            full=np.zeros(len(views));full[idx]=w
            # Prediction fusion and kernel fusion are distinct comparisons.
            for suffix,p in [('prediction',final@full),('kernel',None)]:
                if p is None:
                    # Select fused kernel hyperparameters using inner group CV.
                    scores=np.zeros(len(options))
                    for u,v in GroupKFold(3).split(a,groups=groups[a]):
                        kk,tt=kernels(a[u],a[v]);ka=mix(kk,full);kb=mix(tt,full)
                        for l,(c,e) in enumerate(options):
                            q=SVR(kernel='precomputed',C=c,epsilon=e).fit(ka,y[u]).predict(kb)
                            scores[l]+=np.sum((q-y[v])**2)
                    c,e=options[int(scores.argmin())]
                    p=SVR(kernel='precomputed',C=c,epsilon=e).fit(mix(K,full),y).predict(mix(T,full))
                err=p-actual;label=mode+'_'+suffix
                rows.append(dict(fold=fold,target=g,mode=label,R2=float(1-(err**2).sum()/((actual-actual.mean())**2).sum()),RMSE=float(np.sqrt(np.mean(err**2))),MAE=float(np.mean(abs(err)))))
                preds.extend(dict(fold=fold,target=g,mode=label,SMILES=smiles[i],observed=float(v),predicted=float(q)) for i,v,q in zip(b,actual,p))
            weights.extend(dict(fold=fold,target=g,mode=mode,view=n,weight=float(w)) for n,w in zip(views,full))
        print(fold,g,flush=True);pd.DataFrame(rows).to_csv(out/'fold_metrics.csv',index=False)
pd.DataFrame(preds).to_csv(out/'oof_predictions.csv',index=False)
pd.DataFrame(weights).to_csv(out/'view_weights.csv',index=False)
pd.DataFrame(rows).groupby(['mode','target'])[['R2','RMSE','MAE']].agg(['mean','std']).to_csv(out/'summary.csv')
(out/'provenance.json').write_text(json.dumps(dict(input_sha256=hashes,seed=SEED,views=views,model_revisions=model_revisions,locked_holdout_evaluated=False,limitations='Weights learned from inner OOF prediction fusion, then transferred to kernel fusion; frozen pretrained embeddings; exploratory outer CV; pretraining overlap not audited'),indent=2))
