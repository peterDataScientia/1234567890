from pathlib import Path
src=Path('benchmarks/multitask_cpu/benchmark.py').read_text()
exec(compile(src.split('mu=np.nanmean(Y[tr],axis=0)')[0],'audited_preparation','exec'))
from sklearn.model_selection import GroupKFold
from sklearn.svm import SVR
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from rdkit.Chem import Descriptors
out=Path('representation_output');out.mkdir(exist_ok=True)
mols=[Chem.MolFromSmiles(s) for s in smiles]
desc_names=['MolWt','MolLogP','TPSA','NumHDonors','NumHAcceptors','NumRotatableBonds','RingCount','FractionCSP3','HeavyAtomCount','NumAromaticRings','LabuteASA','BertzCT']
D=np.array([[getattr(Descriptors,n)(m) for n in desc_names] for m in mols],dtype=np.float32)
D[~np.isfinite(D)]=np.nan
def fp(radius,count):
    g=rdFingerprintGenerator.GetMorganGenerator(radius=radius,fpSize=2048,includeChirality=True)
    return np.stack([g.GetCountFingerprintAsNumPy(m) if count else g.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
F={'ECFP4_bit':fp(2,False),'ECFP6_bit':fp(3,False),'ECFP4_count':fp(2,True),'ECFP6_count':fp(3,True)}
def tanimoto(a,b):
    dot=a@b.T
    return dot/np.maximum((a*a).sum(1)[:,None]+(b*b).sum(1)[None,:]-dot,1e-8)
rows=[];predictions=[]
for fold,(tr,te) in enumerate(GroupKFold(5).split(X,groups=groups)):
    assert not set(groups[tr])&set(groups[te])
    for j,target in enumerate(TARGETS):
        a=tr[np.isfinite(Y[tr,j])];b=te[np.isfinite(Y[te,j])]
        y=Y[a,j];actual=Y[b,j]
        imp=SimpleImputer(strategy='median');sc=StandardScaler()
        da=sc.fit_transform(imp.fit_transform(D[a]));db=sc.transform(imp.transform(D[b]))
        preds={}
        for name,f in F.items():
            aa=f[a];bb=f[b]
            k=tanimoto(aa,aa);kt=tanimoto(bb,aa)
            for c in [1.,10.]:
                model=SVR(kernel='precomputed',C=c,epsilon=.1)
                model.fit(k,y);preds[name+'_SVR_C'+str(c)]=model.predict(kt)
            if name=='ECFP4_count':
                ka=np.exp(-((da[:,None,:]-da[None,:,:])**2).mean(2))
                kb=np.exp(-((db[:,None,:]-da[None,:,:])**2).mean(2))
                model=SVR(kernel='precomputed',C=10.,epsilon=.1).fit(.8*k+.2*ka,y)
                preds['hybrid_SVR']=model.predict(.8*kt+.2*kb)
                model=ExtraTreesRegressor(n_estimators=100,min_samples_leaf=2,max_features=.5,n_jobs=2,random_state=SEED)
                model.fit(np.column_stack([aa,da]),y)
                preds['hybrid_ET']=model.predict(np.column_stack([bb,db]))
        preds['fixed_ensemble']=(preds['ECFP4_count_SVR_C10.0']+preds['ECFP6_count_SVR_C10.0']+preds['hybrid_ET'])/3
        for name,p in preds.items():
            err=p-actual
            rows.append(dict(fold=fold,target=target,model=name,n=len(b),RMSE=float(np.sqrt(np.mean(err**2))),MAE=float(np.mean(abs(err))),R2=float(1-np.sum(err**2)/np.sum((actual-actual.mean())**2))))
            predictions.extend(dict(fold=fold,target=target,model=name,SMILES=smiles[i],observed=float(v),predicted=float(q)) for i,v,q in zip(b,actual,p))
        print(fold,target,flush=True)
        pd.DataFrame(rows).to_csv(out/'fold_metrics.csv',index=False)
pd.DataFrame(predictions).to_csv(out/'oof_predictions.csv',index=False)
pd.DataFrame(rows).groupby(['target','model'])[['RMSE','MAE','R2']].agg(['mean','std']).to_csv(out/'summary.csv')
(out/'provenance.json').write_text(json.dumps(dict(input_sha256=hashes,seed=SEED,locked_holdout_evaluated=False,descriptors=desc_names,selection='exploratory CV; independent confirmation required'),indent=2))
