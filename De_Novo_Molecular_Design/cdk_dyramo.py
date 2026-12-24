import copy,json,itertools,hashlib
import numpy as np,pandas as pd,torch
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern
from scipy.special import ndtr
from cdk_reinforce_admet import Scorer,train,evaluate,ROOT
from rnn_inference import load_generator,generate
from applicability_domain import identity,scaffold
WEIGHTS=np.array([.25,.30,.20,.10,.05,.05,.05])
COLS=['r_potency','r_selectivity','ADMET_desirability','r_domain','r_qed','r_sa','r_novelty']
SIM=['CDK2_similarity','CDK4_similarity','CDK6_similarity']
class Gated:
    def __init__(self,base,rho,geometric,excluded):
        self.base=base;self.rho=np.array(rho);self.geometric=geometric;self.excluded=excluded
    def __call__(self,smiles):
        d=self.base(smiles).copy()
        x=d[COLS].to_numpy().clip(0,1)
        r=np.prod(x**WEIGHTS,axis=1) if self.geometric else x@WEIGHTS
        gate=(d[SIM].to_numpy()>=self.rho).all(axis=1)
        gate &= np.array([identity(s) not in self.excluded[0] and scaffold(s) not in self.excluded[1] for s in smiles])
        d['dynamic_AD']=gate
        d['E4_reward']=r*gate
        return d
def main():
    torch.set_num_threads(2);torch.use_deterministic_algorithms(True)
    out=ROOT/'dyramo_outputs';out.mkdir(exist_ok=True)
    path=ROOT/'training_outputs/CDK_generator.trained.pt'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='d6b4e0bee8f0a958a9e158ddc015e709324512e8704afe7cd670cb418f194cb3'
    prior=load_generator(path)
    base=Scorer()
    h=pd.concat([pd.read_csv(ROOT/'data'/f'{t}_test_predictions.csv') for t in ['CDK2','CDK4','CDK6']])
    excluded=(set(h.SMILES.map(identity)),set(h.SMILES.map(scaffold))-{'__ACYCLIC__'})
    fixed=np.array(list(base.domain.thresholds.values()))
    grid=np.array(list(itertools.product([.35,.45,.55,.65],repeat=3)))
    rows=[];hist=[];search=[]
    for seed in [2026,2027,2028]:
        pairs,_=generate(prior,count=2000,max_length=200,temperature=.8,seed=seed+10000)
        ss=[s for _,s in pairs]
        assert ss
        pool=base(ss)
        x=pool[COLS].to_numpy().clip(0,1)
        raw=np.prod(x**WEIGHTS,axis=1)
        eligible=np.array([identity(s) not in excluded[0] and scaffold(s) not in excluded[1] for s in ss])
        sim=pool[SIM].to_numpy()
        def objective(i):
            r=raw*((sim>=grid[i]).all(axis=1)&eligible)
            top=np.sort(r)[-max(1,int(np.ceil(.1*len(r)))):]
            return float(np.sqrt(top.mean()*np.prod(grid[i])**(1/3)))
        rng=np.random.default_rng(seed)
        initial=rng.choice(len(grid),4,replace=False).tolist()
        chosen={}
        for mode in ['random','BO']:
            ids=initial.copy();ys=[objective(i) for i in ids]
            for _ in range(8):
                left=np.array([i for i in range(len(grid)) if i not in ids])
                if mode=='random':i=int(rng.choice(left))
                else:
                    gp=GaussianProcessRegressor(kernel=Matern(length_scale=.2,nu=2.5),alpha=1e-6,normalize_y=True,optimizer=None)
                    gp.fit(grid[ids],ys);mu,sd=gp.predict(grid[left],return_std=True)
                    z=(mu-max(ys))/np.maximum(sd,1e-12)
                    ei=(mu-max(ys))*ndtr(z)+sd*np.exp(-z*z/2)/np.sqrt(2*np.pi)
                    i=int(left[np.argmax(ei)])
                ids.append(i);ys.append(objective(i))
            best=ids[int(np.argmax(ys))];chosen[mode]=grid[best]
            for i,y in zip(ids,ys):search.append(dict(seed=seed,mode=mode,rho2=grid[i,0],rho4=grid[i,1],rho6=grid[i,2],DSS=y))
        for kind,rho,geo in [('D1',fixed,False),('D2',fixed,True),('D3',chosen['random'],True),('D4',chosen['BO'],True)]:
            scorer=Gated(base,rho,geo,excluded)
            prior.requires_grad_(True)
            agent,hist1=train(prior,scorer,seed,steps=60,batch=64)
            for r in hist1:r['kind']=kind
            hist.extend(hist1)
            ck=torch.load(path,map_location='cpu',weights_only=True);ck['model_state']=agent.state_dict()
            torch.save(ck,out/f'{kind}_{seed}.pt')
            for ev in [3026,3027,3028]:
                r=evaluate(agent,scorer,kind,seed,ev,out)
                d=pd.read_csv(out/f'{kind}_{seed}_{ev}.csv')
                hit=(d.dual_pIC50>=6)&(d.selectivity_margin>=1)&d.dynamic_AD&d.novel_known
                r.update(rho2=rho[0],rho4=rho[1],rho6=rho[2],dynamic_coverage=float(d.dynamic_AD.mean()),qualified=int((hit&d.property_screen_pass).sum()),novel_selective_gated=int(hit.sum()))
                rows.append(r)
    pd.DataFrame(rows).to_csv(out/'comparison.csv',index=False)
    pd.DataFrame(hist).to_csv(out/'training_history.csv',index=False)
    pd.DataFrame(search).to_csv(out/'threshold_search.csv',index=False)
    summary=pd.DataFrame(rows).groupby('kind').mean(numeric_only=True).to_dict(orient='index')
    print('AUDIT '+json.dumps(summary),flush=True)
    (out/'audit.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':main()
