import ast,json,csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from he2020 import load_model as _he_load
base=Path(__file__).parent
d=_he_load().data;p=np.array(d['parameters']);names=d['parameter_names']
assert 'k_cyclinE' in names
idx=names.index('k_cyclinE')
class Domain(ast.NodeTransformer):
 def visit_BinOp(self,node):
  self.generic_visit(node)
  if isinstance(node.op,ast.Pow) and isinstance(node.left,ast.Name) and node.left.id in d['states']:
   exponent=eval(compile(ast.Expression(node.right),'<exponent>','eval'),{'__builtins__':{}},dict(zip(names,map(float,p))))
   if not float(exponent).is_integer():
    x=node.left
    node.left=ast.IfExp(test=ast.Compare(left=x,ops=[ast.Gt()],comparators=[ast.Constant(0.)]),body=x,orelse=ast.Constant(0.))
  return node
codes=[compile(ast.fix_missing_locations(Domain().visit(ast.parse(' '.join(e.split()),mode='eval'))),'<real-domain>','eval') for e in d['expressions']]
def solve(y,t,I,w,e,c,method='Radau'):
 q=p.copy();q[idx]*=e;q[38]*=w*(1-I[1])+(1-w)*(1-I[2]);q[41]*=c*(1-I[0])
 def rhs(t,x):
  env=dict(zip(names,map(float,q)));env.update(zip(d['states'],map(float,x)));env.update(E2=.01,ICI=0,palbo=0)
  v=np.array([eval(z,{'__builtins__':{}},env) for z in codes])
  if np.iscomplexobj(v) and np.any(v.imag!=0): raise ValueError('Nonreal derivative')
  return np.asarray(v.real,dtype=float)
 s=solve_ivp(rhs,(0,t),y,method=method,rtol=1e-8,atol=1e-9)
 if not s.success or not np.isfinite(s.y).all() or s.y.min() < -1e-7: raise RuntimeError('Invalid accepted trajectory')
 return s.y[:,-1]

class DuoKin:
 def simulate(self,cdk2_inhibition=0.,cdk4_inhibition=0.,cdk6_inhibition=0.,cyclinE_multiplier=1.,cdk2_flux_multiplier=1.,w4=.7,days=7,method="Radau"):
  I=(cdk2_inhibition,cdk4_inhibition,cdk6_inhibition)
  if not all(np.isfinite(v) and 0<=v<=1 for v in (*I,w4)): raise ValueError("Inhibition and w4 must be fractions in [0,1]")
  e,c=cyclinE_multiplier,cdk2_flux_multiplier
  if not all(np.isfinite(v) and v>0 for v in (e,c,days)): raise ValueError("Positive finite multipliers and days required")
  y=np.ones(14);y[[2,5]]=0;y=solve(y,1000,(0,0,0),.7,e,c,method);y[[2,5]]=0;y[-1]=1
  control=solve(y,24*days,(0,0,0),.7,e,c,method)[-1]
  treated=solve(y,24*days,I,w4,e,c,method)
  return dict(untreated_cell=float(control),treated_cell=float(treated[-1]),relative_cell=float(treated[-1]/control),reduction_percent=float(100*(1-treated[-1]/control)),states=dict(zip(d['states'],map(float,treated))))
def load_model(): return DuoKin()
__version__="1.0.3"
