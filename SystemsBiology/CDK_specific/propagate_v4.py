import ast,json,csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from he2020 import load_model
base=Path(__file__).parent
cal=json.loads((base/'calibration_v3/status.json').read_text())
d=load_model().data;p=np.array(d['parameters'])
codes=[compile(ast.parse(' '.join(e.split()),mode='eval'),'<arithmetic>','eval') for e in d['expressions']]
def solve(y,t,I,w,method):
 q=p.copy();q[38]*=w*(1-I[1])+(1-w)*(1-I[2]);q[41]*=1-I[0]
 def rhs(t,x):
  env=dict(zip(d['parameter_names'],q));env.update(zip(d['states'],x));env.update(E2=.01,ICI=0,palbo=0)
  return np.array([eval(c,{'__builtins__':{}},env) for c in codes])
 s=solve_ivp(rhs,(0,t),y,method=method,rtol=1e-8,atol=1e-9,t_eval=[t])
 assert s.success and np.isfinite(s.y).all() and s.y.min()>-1e-7
 return s.y[:,-1]
y=np.ones(14);y[[2,5]]=0;y=solve(y,1000,(0,0,0),.5,'BDF');y[[2,5]]=0;y[-1]=1
baseline=solve(y,168,(0,0,0),.5,'BDF')[-1]
assert abs(baseline-load_model().simulate(days=7)['cell'][-1])<.002
lo,hi=cal['near_optimal_w4_range'];weights=np.unique(np.r_[np.linspace(lo,hi,44),cal['best_grid_w4']])
rows=[]
for w in weights:
 for s in [.25,.5,.75,.9,.99]:
  for name,I in [('CDK2',(s,0,0)),('CDK4',(0,s,0)),('CDK6',(0,0,s)),('CDK46',(0,s,s)),('CDK24',(s,s,0)),('CDK246',(s,s,s))]:
   a=solve(y,168,I,w,'BDF');b=solve(y,168,I,w,'Radau');err=np.max(abs(a-b));assert err<.002
   rows.append([w,s,name,a[-1],a[-1]/baseline,a[12]/y[12],err])
out=base/'propagation_v4';out.mkdir(exist_ok=True)
def save(name,head,rows):
 with (out/name).open('w') as f:
  z=csv.writer(f);z.writerow(head);z.writerows(rows)
save('scenarios.csv',['w4','inhibition','scenario','cell_fold','cell_vs_control','ppRb_vs_initial','solver_error'],rows)
summary=[]
for s in [.25,.5,.75,.9,.99]:
 for name in ['CDK2','CDK4','CDK6','CDK46','CDK24','CDK246']:
  a=np.array([r[3:6] for r in rows if r[1]==s and r[2]==name])
  summary.append([s,name,*a.min(axis=0),*a.max(axis=0)])
save('envelopes.csv',['inhibition','scenario','min_cell','min_relative_cell','min_ppRb','max_cell','max_relative_cell','max_ppRb'],summary)
(out/'status.json').write_text(json.dumps(dict(rows=len(rows),baseline=baseline,weight_range=[lo,hi],max_solver_error=max(r[-1] for r in rows),full_ode_calibrated=False,independent_validation=False,interpretation='Conditional scenario envelope, not statistical uncertainty. Empirical BrdU weight transfer is an unvalidated assumption. Direct flux inhibition, no PK or toxicity.'),indent=2))
