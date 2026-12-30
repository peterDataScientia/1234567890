"""He et al. 2020 MATLAB-derived numerical reproduction; no refit.
Original data/code CC BY 4.0, DOI 10.1098/rsif.2020.0339.
Source paths are the archived Figshare deposits in this repository.
"""
import ast, csv, hashlib, json, re
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import scipy
from scipy.integrate import solve_ivp

base=Path("SystemsBiology/datasets/He2020")
out=Path("SystemsBiology/He2020_sensitivity/results"); out.mkdir(parents=True,exist_ok=True)
paths=[base/p for p in ("12800870/rsif20200339_si_003.m","12800858/rsif20200339_si_002.m","12800855/rsif20200339_si_004.m","12800867/rsif20200339_si_005.xml")]
ode,main,helper,xml=[p.read_text() for p in paths]
states=[m[0] for m in re.findall(r"^(\w+) = x\((\d+)\);",ode,re.M)]
param_names=[m[0] for m in re.findall(r"^(\w+)\s*=\s*PAR\((\d+)\)",ode,re.M)]
par=np.array([float(i.strip()) for i in re.search(r"PAR\s*=\s*\[([\s\S]*?)\];",main)[1].replace("...","").split(";")])
assert len(states)==14 and len(param_names)==57 and len(par)==59
param_names+=["E2dep1","E2dep2"]
parameters=dict(zip(param_names,par))
clean="\n".join(line.split("%")[0] for line in ode.splitlines()).replace("...","")
exprs=dict(re.findall(r"^\s*(d\w+)\s*=\s*([^;]+);",clean,re.M))
# Only arithmetic expressions from the deposited code; no untrusted code execution.
trees=[]
allowed=(ast.Expression,ast.BinOp,ast.UnaryOp,ast.Name,ast.Load,ast.Constant,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow,ast.USub,ast.UAdd)
for name in states:
    tree=ast.parse(" ".join(exprs["d"+name].split()).replace("^","**"),mode="eval")
    assert all(isinstance(n,allowed) for n in ast.walk(tree))
    assert all(n.id in set(states+param_names+["E2","ICI","palbo"]) for n in ast.walk(tree) if isinstance(n,ast.Name))
    trees.append(compile(tree,"<verified arithmetic>","eval"))
def rhs(t,x,e2,ici,palbo):
    env={**parameters,**dict(zip(states,x)),"E2":e2,"ICI":ici,"palbo":palbo}
    return np.array([eval(c,{"__builtins__":{}},env) for c in trees])

# One-at-a-time finite perturbation: baseline re-equilibrated per parameter.
# All six original conditions use the same perturbed pretreatment state.
import time
start=time.monotonic()
conditions=[("E2",.01,0,0,False),("E2dep",None,0,0,True),("E2ICI500nM",.01,.5,0,False),("E2depICI500nM",None,.5,0,True),("E2palbo1uM",.01,0,1,False),("E2deppalbo1uM",None,0,1,True)]
nominal=parameters.copy()
def solve(x,t0,t1,e2,ici,palbo):
    s=solve_ivp(lambda t,y:rhs(t,y,e2,ici,palbo),(t0,t1),x,method="BDF",rtol=1e-7,atol=1e-8,t_eval=[t1])
    if not s.success or not np.isfinite(s.y).all():raise RuntimeError(s.message)
    if s.y.min() < -1e-7:raise RuntimeError("Negative terminal state")
    return s.y[:,-1].copy()
def experiment():
    x=np.ones(14);x[[2,5]]=0
    y=solve(x,0,1000,.01,0,0)
    steady=float(np.max(abs(rhs(1000,y,.01,0,0)[:-1])))
    y[[2,5]]=0;y[-1]=1
    results={}
    for name,e2,ici,palbo,dep in conditions:
        if dep:
            z=solve(y,0,72,parameters["E2dep1"],ici,palbo)
            z=solve(z,72,168,parameters["E2dep2"],ici,palbo)
        else:
            z=solve(y,0,168,e2,ici,palbo)
        if z[-1]<=0:raise RuntimeError("nonpositive cell number")
        results[name]={"cell":float(z[-1]),"ppRb":float(z[12]),"ppRb_fold":float(z[12]/y[12])}
    return results,steady
baseline,base_residual=experiment()
# Confirm unchanged protocol numerically agrees with saved reproduction.
prior=json.loads(Path("SystemsBiology/He2020_reproduction/results/audit.json").read_text())
baseline_error=max(abs(baseline[k]["cell"]-v["day7_simulated"]) for k,v in prior["cell_number_metrics"].items())
assert baseline_error < .002,baseline_error
rows=[];rank=[];fail=[];residuals=[base_residual]
h=np.log(1.1/.9)
for i,name in enumerate(param_names,1):
    results={}
    for factor in (.9,1.1):
        parameters.update(nominal);parameters[name]=nominal[name]*factor
        try:
            results[factor],resid=experiment();residuals.append(resid)
        except Exception as e:
            fail.append({"parameter":name,"factor":factor,"error":str(e)})
    if len(results)!=2:continue
    lo,hi=results[.9],results[1.1]
    sensitivities=[]
    for k,_,_,_,_ in conditions:
        a,b,c=lo[k]["cell"],baseline[k]["cell"],hi[k]["cell"]
        s=float(np.log(c/a)/h)
        rb_s=float(np.log(hi[k]["ppRb"]/lo[k]["ppRb"])/h) if min(hi[k]["ppRb"],lo[k]["ppRb"])>0 else None
        sensitivities.append(s)
        rows.append({"index":i,"parameter":name,"nominal":nominal[name],"condition":k,"cell_minus10":a,"cell_baseline":b,"cell_plus10":c,"elasticity":s,"minus10_pct_change":100*(a/b-1),"plus10_pct_change":100*(c/b-1),"ppRb_elasticity":rb_s,"ppRb_baseline":baseline[k]["ppRb"]})
    control,palbo=sensitivities[0],sensitivities[4]
    rank.append({"parameter":name,"mean_abs_elasticity":float(np.mean(np.abs(sensitivities))),"max_abs_elasticity":float(np.max(np.abs(sensitivities))),"control_elasticity":control,"palbo_elasticity":palbo,"palbo_to_control_ratio_elasticity":palbo-control})
    print(i,name,flush=True)
parameters.update(nominal)
rank.sort(key=lambda r:r["mean_abs_elasticity"],reverse=True)
def write_csv(name,records):
    if records:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
write_csv("parameter_condition_sensitivity.csv",rows)
write_csv("parameter_rank.csv",rank)
summary={"method":"one-at-a-time +/-10% multiplicative perturbations; log secant elasticity","endpoint":"normalized cell number at 168 h; ppRb absolute state as secondary output","parameters":59,"complete_parameters":len(rank),"conditions":6,"successful_paired_condition_results":len(rows),"baseline":baseline,"baseline_max_absolute_difference_vs_reproduction":baseline_error,"initial_noncell_rhs_max_abs_over_runs":max(residuals),"baseline_initial_noncell_rhs_max_abs":base_residual,"failures":fail,"top_by_mean_absolute_elasticity":rank[:15],"top_by_palbo_to_control_ratio":sorted(rank,key=lambda r:abs(r["palbo_to_control_ratio_elasticity"]),reverse=True)[:10],"elapsed_seconds":time.monotonic()-start,"limitations":["Single nominal parameter set; not global sensitivity or parameter identifiability","Re-equilibrates the published 1000 h pretreatment after each perturbation; includes effects on initial state","Local model sensitivity does not establish experimental kinase selectivity, CDK6 sparing or clinical effects","No refit; no independent validation; mean absolute score equally weights six conditions","Finite perturbation elasticity approximates local sensitivity; large responses may reflect nonlinearities or branch changes"]}
(out/"sensitivity_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
