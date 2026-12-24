"""CDK-specific REINFORCE with frozen prior KL regularization and matched evaluation."""
import copy,json,hashlib
import numpy as np
import pandas as pd
import torch
from torch.distributions import Categorical
from rdkit import Chem,DataStructs,RDLogger
from rnn_inference import load_generator,generate
from qsar_engine import CDKEngine,ROOT
from applicability_domain import CDKDomain,identity,fp,scaffold
from molecular_properties import profile
from reward_function import score
RDLogger.DisableLog("rdApp.error")
class Scorer:
    def __init__(self):
        self.engine=CDKEngine();self.domain=CDKDomain()
        self.train=set(pd.read_csv(ROOT/"data/prepared/generator_train.csv").identity)
        self.known=set(pd.read_csv(ROOT/"data/prepared/all_known_compounds.csv").identity)
        self.cache={}
    def __call__(self,smiles):
        missing=list(dict.fromkeys(s for s in smiles if s not in self.cache))
        if missing:
            d=self.engine.predict(missing)
            d=pd.concat([d,self.domain.predict(missing).drop(columns="SMILES"),pd.DataFrame([profile(s) for s in missing])],axis=1)
            d["novel_train"]=[identity(s) not in self.train for s in missing]
            d["novel_known"]=[identity(s) not in self.known for s in missing]
            d=score(d)
            self.cache.update(zip(missing,d.to_dict("records")))
        return pd.DataFrame([self.cache[s] for s in smiles])
def train(prior,scorer,seed,steps=60,batch=64):
    torch.manual_seed(seed)
    agent=copy.deepcopy(prior).train()
    opt=torch.optim.Adam(agent.parameters(),lr=5e-5)
    vocab=agent.vocab;start=vocab.index("^");stop=vocab.index("$");pad=vocab.index("_")
    baseline=0.;history=[]
    for step in range(steps):
        idx=torch.full((batch,1),start,dtype=torch.long)
        ended=torch.zeros(batch,dtype=torch.bool);state=None;ps=None
        lp=torch.zeros(batch);kl=torch.zeros(batch);length=torch.zeros(batch)
        seq=[[] for _ in range(batch)]
        for _ in range(200):
            logits,state=agent(idx,state)
            with torch.no_grad(): pl,ps=prior(idx,ps)
            a=logits[:,-1,:].clone()/0.8;p=pl[:,-1,:].clone()/0.8
            a[:,[start,pad]]=-1e9;p[:,[start,pad]]=-1e9
            dist=Categorical(logits=a);token=dist.sample();active=~ended
            lp=lp+dist.log_prob(token)*active
            kl=kl+(dist.probs*(torch.log_softmax(a,-1)-torch.log_softmax(p,-1))).sum(-1)*active
            length=length+active
            for i,t in enumerate(token.tolist()):
                if active[i] and t!=stop:seq[i].append(vocab[t])
            ended=ended|(token==stop);idx=token[:,None]
            if ended.all():break
        valid=[];indices=[]
        for i,chars in enumerate(seq):
            m=Chem.MolFromSmiles("".join(chars)) if ended[i] else None
            if m is not None and m.GetNumAtoms():
                valid.append(Chem.MolToSmiles(m,isomericSmiles=True));indices.append(i)
        rewards=torch.zeros(batch)
        if valid:rewards[indices]=torch.tensor(scorer(valid).reward.to_numpy(),dtype=torch.float32)
        mean=float(rewards.mean());loss=-((rewards-baseline).detach()*lp).mean()+0.05*(kl/length.clamp_min(1)).mean()
        opt.zero_grad();loss.backward();torch.nn.utils.clip_grad_norm_(agent.parameters(),1.0);opt.step()
        baseline=0.9*baseline+0.1*mean if step else mean
        row=dict(seed=seed,step=step+1,reward_per_attempt=mean,validity=len(valid)/batch,loss=float(loss.detach()),kl=float((kl/length.clamp_min(1)).mean().detach()))
        assert np.isfinite(list(row.values())).all()
        history.append(row)
        if (step+1)%10==0:print(json.dumps(row),flush=True)
    return agent.eval(),history
def evaluate(model,scorer,kind,train_seed,seed,out):
    pairs,stats=generate(model,count=1000,max_length=200,temperature=0.8,seed=seed)
    smiles=[s for _,s in pairs]
    if not smiles:raise RuntimeError("No valid molecules")
    d=scorer(smiles);fps=[fp(s) for s in smiles]
    sims=[v for i,f in enumerate(fps) for v in DataStructs.BulkTanimotoSimilarity(f,fps[:i])]
    valid=stats["unique_valid"]+stats["duplicates"]
    dual=d.dual_pIC50>=6;selective=dual&(d.joint_selectivity_fold>=10)
    row=dict(kind=kind,train_seed=train_seed,seed=seed,validity=valid/1000,uniqueness=len(d)/valid,novelty=float(d.novel_known.mean()),diversity=1-float(np.mean(sims)) if sims else 0.,mean_reward=float(d.reward.mean()),max_reward=float(d.reward.max()),joint_AD=float(d.joint_in_AD.mean()),dual_hits=int(dual.sum()),selective_hits=int(selective.sum()),selective_AD_hits=int((selective&d.joint_in_AD).sum()))
    print(json.dumps(row),flush=True)
    d.to_csv(out/f"{kind}_{train_seed}_{seed}.csv",index=False)
    return row
def main():
    torch.set_num_threads(2);torch.use_deterministic_algorithms(True)
    path=ROOT/"training_outputs/CDK_generator.trained.pt"
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="d6b4e0bee8f0a958a9e158ddc015e709324512e8704afe7cd670cb418f194cb3"
    prior=load_generator(path);prior.requires_grad_(False)
    scorer=Scorer();out=ROOT/"rl_outputs";out.mkdir(exist_ok=True)
    rows=[];history=[]
    for seed in (3026,3027,3028):
        rows.append(evaluate(prior,scorer,"baseline",0,seed,out))
    for seed in (2026,2027,2028):
        # deepcopy inherits frozen parameters; explicitly unfreeze the trainable agent.
        prior.requires_grad_(True)
        agent,h=train(prior,scorer,seed);prior.requires_grad_(False)
        history.extend(h)
        ck=torch.load(path,map_location="cpu",weights_only=True);ck["model_state"]=agent.state_dict()
        torch.save(ck,out/f"CDK_RL_{seed}.pt")
        for ev in (3026,3027,3028):rows.append(evaluate(agent,scorer,"RL",seed,ev,out))
    pd.DataFrame(history).to_csv(out/"rl_history.csv",index=False)
    pd.DataFrame(rows).to_csv(out/"rl_evaluation.csv",index=False)
if __name__=="__main__":main()
