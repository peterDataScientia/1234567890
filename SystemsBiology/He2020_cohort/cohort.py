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
out=Path("SystemsBiology/He2020_cohort/results"); out.mkdir(parents=True,exist_ok=True)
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


# Cohort-wide association + within-set targeted perturbation (not Sobol indices).
import time, warnings, openpyxl
from scipy.stats import spearmanr
from collections import Counter
started=time.monotonic()
workbook=base/"12800873/rsif20200339_si_007.xlsx"
sheet=openpyxl.load_workbook(workbook,read_only=True,data_only=True).active
rows=list(sheet.iter_rows(min_row=1,max_row=59,min_col=1,max_col=401,values_only=True))
labels=[r[0] for r in rows]
expected="kER kdER kdE2ER kbE2ER kubE2ER kbICIER kubICIER kdICIER kcyclinD1 kdcyclinD1 kcyclinD1E2ER pcyclinD1E2ER1 pcyclinD1E2ER2 kbcyclinD1p21 kubcyclinD1p21 kbcyclinD1palbo kubcyclinD1palbo kcMyc kdcMyc kcMycE2ER pcMycE2ER1 pcMycE2ER2 kcMycRB1pp pcMycRB1pp1 pcMycRB1pp2 kp21 kdp21 pp21cMyc1 pp21cMyc2 kcyclinE kdcyclinE kbcyclinEp21 kubcyclinEp21 kRB1 kdRB1 kRB1RB1pp pRB1RB1pp1 pRB1RB1pp2 kRB1cyclinD1 kRB1pdepho kdRB1p kRB1pcyclinE kRB1ppdepho kdRB1pp pcyclinD1RB11 pcyclinD1RB12 pRB1pdepho1 pRB1pdepho2 pcyclinERB1p1 pcyclinERB1p2 pRB1ppdepho1 pRB1ppdepho2 kpro kproRB1pp pproRB1pp1 pproRB1pp2 kcarrying E2dep1 E2dep2".split()
assert labels==expected,(labels,expected)
cohort=np.array([r[1:] for r in rows],dtype=float).T
assert cohort.shape==(400,59) and np.isfinite(cohort).all() and (cohort>0).all()
focus=["k_cyclinE","k_p21","k_RbcyclinE"]
def solve(y,t,ici=0,palbo=0):
    # NumPy floating point warnings from rejected intermediate steps are allowed;
    # a solver failure or invalid terminal state is reported, never imputed.
    with np.errstate(invalid="ignore",over="ignore",divide="ignore"):
        s=solve_ivp(lambda t,x:rhs(t,x,.01,ici,palbo),(0,t),y,method="BDF",rtol=1e-6,atol=1e-7,t_eval=[t])
    if not s.success or not np.isfinite(s.y).all() or s.y.min()<-1e-7:raise RuntimeError(str(s.message))
    return s.y[:,-1].copy()
def experiment(values):
    parameters.update(zip(param_names,values))
    y=np.ones(14);y[[2,5]]=0
    y=solve(y,1000); residual=float(np.max(abs(rhs(1000,y,.01,0,0)[:-1])))
    y[[2,5]]=0;y[-1]=1
    c=solve(y,168)[-1];p=solve(y,168,palbo=1)[-1]
    if min(c,p)<=0:raise RuntimeError("nonpositive cell number")
    return dict(control=float(c),palbo=float(p),ratio=float(p/c),initial_rhs_residual=residual)
def write_csv(name,records):
    if records:
        with (out/name).open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
baseline=[];effects=[];fail=[];elapsed_limit=390
for i,params in enumerate(cohort,1):
    if time.monotonic()-started>elapsed_limit:
        fail.append({"set":i,"parameter":"budget","factor":1,"reason":"time budget; remaining sets skipped"});break
    try:
        b=experiment(params);baseline.append({"set":i,**b})
    except Exception as e:
        fail.append({"set":i,"parameter":"baseline","factor":1,"reason":str(e)});continue
    for name in focus:
        k=param_names.index(name);pairs={}
        for factor in (.9,1.1):
            v=params.copy();v[k]*=factor
            try:pairs[factor]=experiment(v)
            except Exception as e:fail.append({"set":i,"parameter":name,"factor":factor,"reason":str(e)})
        if len(pairs)==2:
            a,c=pairs[.9],pairs[1.1]
            effects.append({"set":i,"parameter":name,"nominal":params[k],
                **{f"{key}_{suffix}":v for key in ("control","palbo","ratio") for suffix,v in (("minus10",a[key]),("baseline",b[key]),("plus10",c[key]),("elasticity",float(np.log(c[key]/a[key])/np.log(1.1/.9))))},
                "minus10_palbo_pct":100*(a["palbo"]/b["palbo"]-1),"plus10_palbo_pct":100*(c["palbo"]/b["palbo"]-1)})
    if i%20==0:print("cohort",i,"elapsed",round(time.monotonic()-started,1),"failures",len(fail),flush=True)
write_csv("cohort_baseline.csv",baseline);write_csv("targeted_perturbations.csv",effects);write_csv("failures.csv",fail)
write_csv("parameter_mapping.csv",[{"index":i,"workbook_label":a,"model_name":b} for i,(a,b) in enumerate(zip(labels,param_names),1)])
assert baseline
valid=cohort[[b["set"]-1 for b in baseline],:]
associations=[]
for j,name in enumerate(param_names):
    v=valid[:,j];constant=bool(np.all(v==v[0]))
    record={"parameter":name,"constant_in_valid_cohort":constant}
    for key in ("control","palbo","ratio"):
        y=np.array([b[key] for b in baseline])
        rho=None if constant or np.all(y==y[0]) or len(y)<3 else float(spearmanr(v,y).statistic)
        record[key+"_spearman_rho"]=rho
    associations.append(record)
write_csv("cohort_rank_correlations.csv",associations)
def stats(vals):
    a=np.asarray(vals,dtype=float)
    if not len(a):return {"n":0}
    return {"n":len(a),"median":float(np.median(a)),"q05":float(np.quantile(a,.05)),"q25":float(np.quantile(a,.25)),"q75":float(np.quantile(a,.75)),"q95":float(np.quantile(a,.95)),"positive_pct":float(100*np.mean(a>0)),"negative_pct":float(100*np.mean(a<0))}
result={"workbook_sha256":hashlib.sha256(workbook.read_bytes()).hexdigest(),"workbook_sets":400,"parameters":59,"exact_unique_sets":len(np.unique(cohort,axis=0)),"baseline_completed":len(baseline),"paired_perturbations_completed":len(effects),"failure_count":len(fail),"elapsed_seconds":time.monotonic()-started,"max_initial_noncell_rhs_residual":max(b["initial_rhs_residual"] for b in baseline),"baseline_distribution":{k:stats([b[k] for b in baseline]) for k in ("control","palbo","ratio")},"focused":{},"top_associations_by_palbo_ratio":sorted([r for r in associations if r["ratio_spearman_rho"] is not None],key=lambda r:abs(r["ratio_spearman_rho"]),reverse=True)[:10],"limitations":["Cohort associations use potentially correlated/non-independent author parameter fits; constant rows excluded","Not variance-based global sensitivity; two-condition focused robustness audit only","Perturbations re-equilibrate the initial state, not direct inhibitor perturbations","No fit, independent validation, or CDK2/4/6 separation"]}
for name in focus:
    rr=[r for r in effects if r["parameter"]==name]
    result["focused"][name]={key:stats([r[key] for r in rr]) for key in ("control_elasticity","palbo_elasticity","ratio_elasticity","minus10_palbo_pct","plus10_palbo_pct")}
(out/"cohort_summary.json").write_text(json.dumps(result,indent=2)+"\n");print(json.dumps(result,indent=2))
