from pathlib import Path
# Reuse audited preparation without executing original training.
src=Path('benchmarks/multitask_cpu/benchmark.py').read_text()
exec(compile(src.split('mu=np.nanmean(Y[tr],axis=0)')[0], 'benchmark_preparation', 'exec'))
from sklearn.model_selection import GroupKFold
import copy
out=Path('optimization_output');out.mkdir(exist_ok=True)
rows=[]; predictions=[]
configs=[('baseline',256,128,.1,.001,False),('balanced',256,128,.25,.001,True),('compact',128,64,.2,.0005,True)]
tasks=[('seven',list(range(7))),('cdk',list(range(3)))]+[(g,[j]) for j,g in enumerate(TARGETS)]
for fold,(outer,te) in enumerate(GroupKFold(5).split(X,groups=groups)):
    a,b=next(GroupShuffleSplit(n_splits=1,test_size=.15,random_state=SEED+fold).split(X[outer],groups=groups[outer]))
    fit,stop=outer[a],outer[b]
    assert not set(groups[fit])&set(groups[stop]) and not set(groups[outer])&set(groups[te])
    for scope,js in tasks:
        for name,h1,h2,drop,lr,balanced in configs:
            t0=time.perf_counter()
            torch.manual_seed(SEED+fold)
            rr=np.random.default_rng(SEED+fold)
            y=Y[:,js];mu=np.nanmean(y[fit],axis=0);sd=np.nanstd(y[fit],axis=0)
            assert np.all(sd>0)
            z=(y-mu)/sd
            ids=fit[np.isfinite(y[fit]).any(axis=1)]
            weights=1/np.isfinite(y[ids]).sum(axis=0) if balanced else np.ones(len(js))
            w=torch.tensor(weights/weights.mean(),dtype=torch.float32)
            model=nn.Sequential(nn.Linear(BITS,h1),nn.ReLU(),nn.Dropout(drop),nn.Linear(h1,h2),nn.ReLU(),nn.Dropout(drop),nn.Linear(h2,len(js)))
            opt=torch.optim.AdamW(model.parameters(),lr=lr,weight_decay=.001)
            best=float('inf');state=None;stale=0
            def predict(ii):
                model.eval()
                with torch.no_grad():
                    return np.concatenate([model(torch.from_numpy(X[ii[k:k+128]]).float()).numpy() for k in range(0,len(ii),128)])
            for ep in range(30):
                model.train();order=rr.permutation(ids)
                for k in range(0,len(order),128):
                    ii=order[k:k+128];yy=torch.from_numpy(z[ii]);mask=torch.isfinite(yy)
                    p=model(torch.from_numpy(X[ii]).float())
                    ww=w.expand_as(p)[mask]
                    loss=((p[mask]-yy[mask]).square()*ww).sum()/ww.sum()
                    opt.zero_grad();loss.backward();opt.step()
                pp=predict(stop);score=float(np.nanmean(np.nanmean((pp-z[stop])**2,axis=0)))
                if score<best-1e-5:
                    best=score;state=copy.deepcopy(model.state_dict());stale=0;best_epoch=ep+1
                else: stale+=1
                if stale>=5:break
            model.load_state_dict(state);pp=predict(te)*sd+mu
            for k,j in enumerate(js):
                m=np.isfinite(y[te,k]);actual=y[te,k][m];pred=pp[m,k];err=pred-actual
                rows.append(dict(fold=fold,scope=scope,config=name,target=TARGETS[j],n=len(actual),RMSE=float(np.sqrt(np.mean(err**2))),MAE=float(np.mean(abs(err))),R2=float(1-np.sum(err**2)/np.sum((actual-actual.mean())**2)),best_epoch=best_epoch,seconds=time.perf_counter()-t0))
                predictions.extend(dict(fold=fold,scope=scope,config=name,target=TARGETS[j],SMILES=smiles[i],observed=float(v),predicted=float(p)) for i,v,p in zip(te[m],actual,pred))
            print(fold,scope,name,best_epoch,flush=True)
            pd.DataFrame(rows).to_csv(out/'fold_metrics.csv',index=False)
pd.DataFrame(predictions).to_csv(out/'oof_predictions.csv',index=False)
d=pd.DataFrame(rows)
d.groupby(['scope','config','target'])[['RMSE','MAE','R2']].agg(['mean','std']).to_csv(out/'summary.csv')
(out/'provenance.json').write_text(json.dumps(dict(input_sha256=hashes,seed=SEED,locked_holdout_evaluated=False,selection='exploratory CV; independent confirmation required',peak_ram_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024),indent=2))
