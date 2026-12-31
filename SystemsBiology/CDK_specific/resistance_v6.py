import ast,json,csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from he2020 import load_model
base=Path(__file__).parent
d=load_model().data;p=np.array(d['parameters']);names=d['parameter_names']
assert 'k_cyclinE' in names
idx=names.index('k_cyclinE')
codes=[compile(ast.parse(' '.join(e.split()),mode='eval'),'<arithmetic>','eval') for e in d['expressions']]
def solve(y,t,I,w,e,c,method='BDF'):
 q=p.copy();q[idx]*=e;q[38]*=w*(1-I[1])+(1-w)*(1-I[2]);q[41]*=c*(1-I[0])
 def rhs(t,x):
  env=dict(zip(names,q));env.update(zip(d['states'],x));env.update(E2=.01,ICI=0,palbo=0)
  return np.array([eval(z,{'__builtins__':{}},env) for z in codes])
 s=solve_ivp(rhs,(0,t),y,method=method,rtol=1e-8,atol=1e-9,t_eval=[t])
 assert s.success and np.isfinite(s.y).all() and s.y.min()>-1e-7
 return s.y[:,-1]
rows=[]
for e in [1,2,4,5]:
 for c in [1,2,3]:
  y=np.ones(14);y[[2,5]]=0;y=solve(y,1000,(0,0,0),.7,e,c);y[[2,5]]=0;y[-1]=1
  control=solve(y,168,(0,0,0),.7,e,c)[-1]
  if e==c==1:assert abs(control-load_model().simulate(days=7)['cell'][-1])<.002
  for w in [.41,.7,.84]:
   for s in [.25,.5,.75,.9,.99]:
    for name,I in [('CDK2',(s,0,0)),('CDK4',(0,s,0)),('CDK6',(0,0,s)),('CDK46',(0,s,s)),('CDK24',(s,s,0)),('CDK246',(s,s,s))]:
     a=solve(y,168,I,w,e,c);b=solve(y,168,I,w,e,c,'Radau');err=np.max(abs(a-b));assert err<.002
     rows.append([e,c,w,s,name,control,a[-1],a[-1]/control,a[12]/max(y[12],1e-15),err])
out=base/'resistance_v6';out.mkdir(exist_ok=True)
def save(name,head,rows):
 with (out/name).open('w') as f:
  z=csv.writer(f);z.writerow(head);z.writerows(rows)
save('scenarios.csv',['cyclinE_synthesis_multiplier','CDK2_flux_multiplier','w4','inhibition','strategy','untreated_cell','treated_cell','relative_cell','ppRb_vs_initial','solver_error'],rows)
groups={}
for r in rows:groups.setdefault(tuple(r[:4]),{})[r[4]]=r
contrasts=[]
for key,g in groups.items():
 contrasts.append([*key,1-g['CDK24'][6]/g['CDK2'][6],g['CDK24'][6]-g['CDK246'][6],g['CDK46'][7]])
save('contrasts.csv',['cyclinE_multiplier','CDK2_flux_multiplier','w4','inhibition','dual_incremental_reduction_vs_CDK2','dual_minus_triple_relative_cell','CDK46_relative_cell'],contrasts)
(out/'status.json').write_text(json.dumps(dict(rows=len(rows),contrasts=len(contrasts),max_solver_error=max(r[-1] for r in rows),calibrated=False,validated=False,interpretation='Hypothetical fixed phenotypes, not measured resistant cell lines. Multipliers are scenario assumptions, not conversion of RNA fold change to catalytic activity. No adaptive resistance dynamics, PK or toxicity.'),indent=2))
