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
out=Path("SystemsBiology/He2020_reproduction/results"); out.mkdir(parents=True,exist_ok=True)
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
ns={"s":"http://www.sbml.org/sbml/level2/version4"}
root=ET.fromstring(xml)
sp=root.findall(".//s:listOfSpecies/s:species",ns)
p_xml={p.get("name"):p for p in root.findall(".//s:listOfParameters/s:parameter",ns)}
for name,val in parameters.items():
    v=float(p_xml[name].get("value"))
    assert np.isclose(v,val/1000 if name=="k_pro" else val,rtol=1e-12,atol=1e-15),name
sp_name={p.get("name"):p for p in sp}
sbml_init=np.array([float(sp_name[n].get("initialAmount",sp_name[n].get("initialConcentration","nan"))) for n in states])
audit={"states":states,"parameters":len(par),"kinetic_growth_parameters":57,"estrogen_deprivation_parameters":2,"sbml_species":len(sp),"sbml_rate_rules":len(root.findall(".//s:rateRule",ns)),"sbml_assignment_rules":len(root.findall(".//s:assignmentRule",ns)),"sbml_events":len(root.findall(".//s:event",ns)),"parameter_values_match_sbml_after_k_pro_scaling":True,"time_unit":"hours","external_treatment_concentrations":"micromolar in MATLAB main; SBML encodes micromole amounts, not verified physical intracellular concentrations","observables":"normalized fold relative to treatment start","source_sha256":{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},"scipy":scipy.__version__,"numpy":np.__version__}
with (out/"parameters.csv").open("w") as f:
    w=csv.writer(f);w.writerow(["index","name","matlab_value","sbml_value","sbml_unit"])
    for i,(n,v) in enumerate(parameters.items(),1):w.writerow([i,n,v,p_xml[n].get("value"),p_xml[n].get("units","unspecified")])
def integrate(method,rtol,atol,initial,t0,t1,e2,ici,palbo,grid):
    s=solve_ivp(lambda t,y:rhs(t,y,e2,ici,palbo),(t0,t1),initial,method=method,rtol=rtol,atol=atol,t_eval=grid)
    assert s.success and np.isfinite(s.y).all(),s.message
    return s.y
def obs(x):
    a=np.vstack([x[6],x[3]+x[4]+x[5],x[0]+x[1]+x[2],x[7]+x[4]+x[9],x[12],x[10]+x[11]+x[12],x[13]])
    return a/a[:,0,None]
conditions=[("E2",.01,0,0,False),("E2dep",par[57],0,0,True),("E2ICI500nM",.01,.5,0,False),("E2depICI500nM",par[57],.5,0,True),("E2palbo1uM",.01,0,1,False),("E2deppalbo1uM",par[57],0,1,True)]
def run(method,rtol,atol):
    init=np.ones(14);init[[2,5]]=0
    y=integrate(method,rtol,atol,init,0,1000,.01,0,0,[1000])[:,-1]
    y[[2,5]]=0;y[-1]=1
    data={}
    for name,e2,ici,palbo,dep in conditions:
        if dep:
            a=integrate(method,rtol,atol,y,0,72,e2,ici,palbo,np.arange(73))
            b=integrate(method,rtol,atol,a[:,-1],72,200,par[58],ici,palbo,np.arange(72,201))
            x=np.column_stack([a,b[:,1:]])
        else:
            x=integrate(method,rtol,atol,y,0,200,e2,ici,palbo,np.arange(201))
        assert x.min()>-1e-7,(name,x.min())
        data[name]=(x,obs(x))
    return y,data
initial,data=run("BDF",1e-6,1e-6)
initial2,data2=run("Radau",1e-8,1e-9)
audit["initial_state_max_abs_difference_vs_SBML"]=float(np.max(abs(initial-sbml_init)))
audit["solver_comparison_max_abs_normalized_difference"]=float(max(np.max(abs(data[k][1]-data2[k][1])) for k in data))
audit["initial_noncell_rhs_max_abs"]=float(np.max(abs(rhs(0,initial,.01,0,0)[:-1])))
def observed(name,field):
    m=re.search(r"Out"+name+r"proCounter\."+field+r"\s*=\s*\[([^\]]+)\]",main)
    return np.array([float(v) for v in m[1].split(",")])
times=np.array([0,24,72,144,168]); rows=[];metrics={}
for name,_,_,_,_ in conditions:
    y=observed(name,"mean"); se=observed(name,"sem"); pred=data[name][1][-1,times]
    for t,a,e,b in zip(times,y,se,pred):rows.append([name,t,t/24,a,e,b,b-a])
    metrics[name]={"day7_observed":float(y[-1]),"day7_simulated":float(pred[-1]),"rmse_excluding_baseline":float(np.sqrt(np.mean((pred[1:]-y[1:])**2)))}
with (out/"cell_number_comparison.csv").open("w") as f:
    w=csv.writer(f);w.writerow(["condition","time_h","time_day","observed_mean_normalized","observed_sem","simulated_normalized","residual"]);w.writerows(rows)
with (out/"trajectories.csv").open("w") as f:
    w=csv.writer(f);w.writerow(["condition","time_h",*states,"cMyc_fold","cyclinD1_total_fold","ER_total_fold","p21_total_fold","ppRb_fold","Rb_total_fold","cell_fold"])
    for name,(x,o) in data.items():
        for t in range(201):w.writerow([name,t,*x[:,t],*o[:,t]])
audit["cell_number_metrics"]=metrics
audit["limitations"]=["Python arithmetic port of MATLAB RHS; original MATLAB ode23tb was not executed","BDF tolerance matches original; Radau tighter cross-check","Comparison uses author-provided normalized means from main script, not independent validation or raw replicate reprocessing","No fit, no CDK2-specific inhibitor or CDK4/CDK6 split, no toxicity model","SBML checked for parameter values, state counts and initial condition, not independent SBML trajectory reproduction"]
(out/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")
print(json.dumps(audit,indent=2))
