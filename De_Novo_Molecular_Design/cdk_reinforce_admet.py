"""CDK-specific REINFORCE with frozen prior KL regularization and matched evaluation."""
import copy,json,hashlib
from collections import Counter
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
from admet_ai import ADMETModel
RDLogger.DisableLog("rdApp.error")
class Scorer:
    def __init__(self):
        self.engine=CDKEngine();self.domain=CDKDomain()
        self.train=set(pd.read_csv(ROOT/"data/prepared/generator_train.csv").identity)
        self.known=set(pd.read_csv(ROOT/"data/prepared/all_known_compounds.csv").identity)
        self.cache={};self.admet=ADMETModel()
    def __call__(self,smiles):
        missing=list(dict.fromkeys(s for s in smiles if s not in self.cache))
        if missing:
            d=self.engine.predict(missing)
            d=pd.concat([d,self.domain.predict(missing).drop(columns="SMILES"),pd.DataFrame([profile(s) for s in missing])],axis=1)
            d["novel_train"]=[identity(s) not in self.train for s in missing]
            d["novel_known"]=[identity(s) not in self.known for s in missing]
            d=score(d)
            p=self.admet.predict(smiles=missing)
            assert list(p.index.astype(str))==missing
            weights={"HIA_Hou":.05,"Solubility_AqSolDB":.10,"Caco2_Wang":.10,"CYP3A4_Veith":.10,"CYP2D6_Veith":.05,"CYP2C9_Veith":.05,"hERG":.20,"AMES":.15,"DILI":.20}
            des=np.zeros(len(d))
            for k,w in weights.items():
                x=p[k].to_numpy()
                assert np.isfinite(x).all()
                d[k]=x
                if k=="Solubility_AqSolDB": v=1/(1+np.exp(-np.clip(x+4,-60,60)))
                elif k=="Caco2_Wang": v=1/(1+np.exp(-np.clip(2*(x+4.69897),-60,60)))
                else:
                    assert ((x>=0)&(x<=1)).all()
                    v=x if k=="HIA_Hou" else 1-x
                des+=w*v
            d["ADMET_desirability"]=des
            d["E4_reward"]=.25*d.r_potency+.30*d.r_selectivity+.20*des+.10*d.r_domain+.05*d.r_qed+.05*d.r_sa+.05*d.r_novelty
            self.cache.update(zip(missing,d.to_dict("records")))
        return pd.DataFrame([self.cache[s] for s in smiles])
def train(prior,scorer,seed,steps=60,batch=64):
    torch.manual_seed(seed)
    agent=copy.deepcopy(prior).train()
    opt=torch.optim.Adam(agent.parameters(),lr=5e-5)
    vocab=agent.vocab;start=vocab.index("^");stop=vocab.index("$");pad=vocab.index("_")
    baseline=0.;history=[];seen=Counter();scaffolds=Counter()
    for step in range(steps):
        idx=torch.full((batch,1),start,dtype=torch.long)
        ended=torch.zeros(batch,dtype=torch.bool);state=None;ps=None
        lp=torch.zeros(batch);kl=torch.zeros(batch);length=torch.zeros(batch);entropy=torch.zeros(batch)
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
            entropy=entropy+dist.entropy()*active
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
        if valid:
            d=scorer(valid)
            margin=d.selectivity_margin.to_numpy()
            sel=1/(1+np.exp(-np.clip(3*(margin-1),-60,60)))
            raw=d.E4_reward.to_numpy()
            adjusted=[]
            for s,r in zip(valid,raw):
                ident=identity(s);g=scaffold(s)
                adjusted.append(r*(1+seen[ident])**(-0.5)*(1+scaffolds[g]/20)**(-0.5))
                seen[ident]+=1;scaffolds[g]+=1
            rewards[indices]=torch.tensor(adjusted,dtype=torch.float32)
        mean=float(rewards.mean());loss=-((rewards-baseline).detach()*lp).mean()+0.15*(kl/length.clamp_min(1)).mean()-0.01*(entropy/length.clamp_min(1)).mean()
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
    row=dict(kind=kind,train_seed=train_seed,seed=seed,validity=valid/1000,uniqueness=len(d)/valid,novelty=float(d.novel_known.mean()),diversity=1-float(np.mean(sims)) if sims else 0.,mean_reward=float(d.reward.mean()),mean_E4_reward=float(d.E4_reward.mean()),mean_ADMET=float(d.ADMET_desirability.mean()),max_reward=float(d.reward.max()),joint_AD=float(d.joint_in_AD.mean()),dual_hits=int(dual.sum()),selective_hits=int(selective.sum()),selective_AD_hits=int((selective&d.joint_in_AD).sum()))
    print(json.dumps(row),flush=True)
    d.to_csv(out/f"{kind}_{train_seed}_{seed}.csv",index=False)
    return row
def main():
    torch.set_num_threads(2);torch.use_deterministic_algorithms(True)
    path=ROOT/"training_outputs/CDK_generator.trained.pt"
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="d6b4e0bee8f0a958a9e158ddc015e709324512e8704afe7cd670cb418f194cb3"
    prior=load_generator(path);prior.requires_grad_(False)
    scorer=Scorer();out=ROOT/"rl_admet_outputs";out.mkdir(exist_ok=True)
    rows=[];history=[]
    corpus=pd.read_csv(ROOT/"data/prepared/generator_train.csv")
    predictions=scorer.engine.predict(corpus.SMILES)
    diagnostic=dict(n=len(predictions),max_margin=float(predictions.selectivity_margin.max()),
        dual_hits=int((predictions.dual_pIC50>=6).sum()),
        selective_hits=int(((predictions.dual_pIC50>=6)&(predictions.joint_selectivity_fold>=10)).sum()))
    print("FEASIBILITY "+json.dumps(diagnostic),flush=True)
    (out/"feasibility.json").write_text(json.dumps(diagnostic,indent=2))
    for seed in (3026,3027,3028):
        rows.append(evaluate(prior,scorer,"baseline",0,seed,out))
    for seed in (2026,2027,2028):
        # deepcopy inherits frozen parameters; explicitly unfreeze the trainable agent.
        prior.requires_grad_(True)
        agent,h=train(prior,scorer,seed);prior.requires_grad_(False)
        history.extend(h)
        ck=torch.load(path,map_location="cpu",weights_only=True);ck["model_state"]=agent.state_dict()
        torch.save(ck,out/f"CDK_RL_{seed}.pt")
        for ev in (3026,3027,3028):rows.append(evaluate(agent,scorer,"E4",seed,ev,out))
    pd.DataFrame(history).to_csv(out/"rl_history.csv",index=False)
    pd.DataFrame(rows).to_csv(out/"rl_evaluation.csv",index=False)
if __name__=="__main__":main()
