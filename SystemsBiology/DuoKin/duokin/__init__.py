import ast,json,csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from he2020 import load_model as _he_load
base=Path(__file__).parent
d=_he_load().data;p=np.array(d['parameters']);names=d['parameter_names']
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

class DuoKin:
 def simulate(self,cdk2_inhibition=0.,cdk4_inhibition=0.,cdk6_inhibition=0.,cyclinE_multiplier=1.,cdk2_flux_multiplier=1.,w4=.7,days=7,method="BDF"):
  I=(cdk2_inhibition,cdk4_inhibition,cdk6_inhibition)
  if not all(np.isfinite(v) and 0<=v<=1 for v in (*I,w4)): raise ValueError("Inhibition and w4 must be fractions in [0,1]")
  e,c=cyclinE_multiplier,cdk2_flux_multiplier
  if not all(np.isfinite(v) and v>0 for v in (e,c,days)): raise ValueError("Positive finite multipliers and days required")
  y=np.ones(14);y[[2,5]]=0;y=solve(y,1000,(0,0,0),.7,e,c,method);y[[2,5]]=0;y[-1]=1
  control=solve(y,24*days,(0,0,0),.7,e,c,method)[-1]
  treated=solve(y,24*days,I,w4,e,c,method)
  return dict(untreated_cell=float(control),treated_cell=float(treated[-1]),relative_cell=float(treated[-1]/control),reduction_percent=float(100*(1-treated[-1]/control)),states=dict(zip(d['states'],map(float,treated))))
def load_model(): return DuoKin()
__version__="1.0.0"
