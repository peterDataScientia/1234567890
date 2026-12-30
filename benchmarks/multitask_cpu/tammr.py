from pathlib import Path
src=Path('benchmarks/multitask_cpu/benchmark.py').read_text()
exec(compile(src.split('mu=np.nanmean(Y[tr],axis=0)')[0],'audited_preparation','exec'))
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from rdkit.Chem import Descriptors, MACCSkeys
import copy
out=Path('tammr_output');out.mkdir(exist_ok=True)
mols=[Chem.MolFromSmiles(s) for s in smiles]
views=[]
for radius,count in [(2,False),(3,True)]:
    g=rdFingerprintGenerator.GetMorganGenerator(radius=radius,fpSize=2048,includeChirality=True)
    views.append(np.stack([g.GetCountFingerprintAsNumPy(m) if count else g.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32))
views[1]=np.log1p(views[1])
views.append(np.stack([np.array(MACCSkeys.GenMACCSKeys(m)) for m in mols]).astype(np.float32))
names=['MolWt','MolLogP','TPSA','NumHDonors','NumHAcceptors','NumRotatableBonds','RingCount','FractionCSP3','HeavyAtomCount','NumAromaticRings','LabuteASA','BertzCT']
D=np.array([[getattr(Descriptors,n)(m) for n in names] for m in mols],dtype=np.float32);D[~np.isfinite(D)]=np.nan
view_names=['ECFP4_bit','ECFP6_count','MACCS','physicochemical']
class Fusion(nn.Module):
    def __init__(self,dims,mode):
        super().__init__();self.mode=mode
        self.enc=nn.ModuleList([nn.Sequential(nn.Linear(d,128),nn.LayerNorm(128),nn.GELU(),nn.Dropout(.2),nn.Linear(128,64)) for d in dims])
        self.gate=nn.Linear(64,7)
        self.bias=nn.Parameter(torch.zeros(7,len(dims)))
        self.head=nn.ModuleList([nn.Sequential(nn.Linear(64 if mode!='concat' else 64*len(dims),64),nn.GELU(),nn.Dropout(.2),nn.Linear(64,1)) for _ in TARGETS])
    def forward(self,x):
        h=torch.stack([e(v) for e,v in zip(self.enc,x)],dim=1)
        if self.mode=='adaptive': w=torch.softmax(self.gate(h).transpose(1,2)+self.bias,dim=-1)
        else: w=torch.ones(h.shape[0],7,h.shape[1],device=h.device)/h.shape[1]
        z=torch.einsum('btv,bvd->btd',w,h)
        return torch.cat([head(h.flatten(1) if self.mode=='concat' else z[:,j]) for j,head in enumerate(self.head)],dim=1),w
rows=[];preds=[];weights=[]
for fold,(outer,te) in enumerate(GroupKFold(5).split(X,groups=groups)):
    a,b=next(GroupShuffleSplit(n_splits=1,test_size=.15,random_state=SEED+fold).split(X[outer],groups=groups[outer]))
    fit,stop=outer[a],outer[b]
    assert not set(groups[outer])&set(groups[te])
    imp=SimpleImputer(strategy='median').fit(D[fit]);sc=StandardScaler().fit(imp.transform(D[fit]))
    vv=views+[sc.transform(imp.transform(D)).astype(np.float32)]
    mu=np.nanmean(Y[fit],axis=0);sd=np.nanstd(Y[fit],axis=0);Z=(Y-mu)/sd
    def batch(ii):return [torch.from_numpy(v[ii]) for v in vv]
    for mode in ['uniform','concat','adaptive']:
        torch.manual_seed(SEED+fold);rr=np.random.default_rng(SEED+fold)
        model=Fusion([v.shape[1] for v in vv],mode)
        opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.001)
        tw=torch.tensor(1/np.isfinite(Y[fit]).sum(0),dtype=torch.float32);tw/=tw.mean()
        best=float('inf');stale=0
        def predict(ii):
            model.eval();pp=[];ww=[]
            with torch.no_grad():
                for k in range(0,len(ii),128):
                    p,w=model(batch(ii[k:k+128]));pp.append(p.numpy());ww.append(w.numpy())
            return np.concatenate(pp),np.concatenate(ww)
        for ep in range(40):
            model.train();order=rr.permutation(fit)
            for k in range(0,len(order),128):
                ii=order[k:k+128];y=torch.from_numpy(Z[ii]);m=torch.isfinite(y)
                p,w=model(batch(ii));q=tw.expand_as(p)[m]
                loss=((p[m]-y[m]).square()*q).sum()/q.sum()
                opt.zero_grad();loss.backward();opt.step()
            p,_=predict(stop);score=float(np.nanmean(np.nanmean((p-Z[stop])**2,axis=0)))
            if score<best-1e-5:best=score;state=copy.deepcopy(model.state_dict());stale=0;best_epoch=ep+1
            else:stale+=1
            if stale>=6:break
        model.load_state_dict(state);p,w=predict(te);p=p*sd+mu
        for j,g in enumerate(TARGETS):
            m=np.isfinite(Y[te,j]);a=Y[te,j][m];b=p[m,j];e=b-a
            rows.append(dict(fold=fold,mode=mode,target=g,n=len(a),R2=float(1-(e**2).sum()/((a-a.mean())**2).sum()),RMSE=float(np.sqrt(np.mean(e**2))),MAE=float(np.mean(abs(e))),best_epoch=best_epoch,parameters=sum(q.numel() for q in model.parameters() if q.requires_grad)))
            preds.extend(dict(fold=fold,mode=mode,target=g,SMILES=smiles[i],observed=float(v),predicted=float(q)) for i,v,q in zip(te[m],a,b))
            if mode=='adaptive':
                weights.extend(dict(fold=fold,target=g,view=n,mean_weight=float(w[m,j,k].mean())) for k,n in enumerate(view_names))
        print(fold,mode,best_epoch,flush=True)
        pd.DataFrame(rows).to_csv(out/'fold_metrics.csv',index=False)
pd.DataFrame(preds).to_csv(out/'oof_predictions.csv',index=False)
pd.DataFrame(weights).to_csv(out/'attention_weights.csv',index=False)
pd.DataFrame(rows).groupby(['mode','target'])[['R2','RMSE','MAE']].agg(['mean','std']).to_csv(out/'summary.csv')
(out/'provenance.json').write_text(json.dumps(dict(input_sha256=hashes,seed=SEED,views=view_names,locked_holdout_evaluated=False,limitations='exploratory pilot; attention not causal attribution; no pretrained embeddings yet'),indent=2))
