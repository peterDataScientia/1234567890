"""Exploratory global sensitivity; no experimental fitting."""
import ast,csv,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import qmc,spearmanr
from he2020 import load_model
d=load_model().data;p=np.array(d['parameters'])
codes=[compile(ast.parse(' '.join(e.split()),mode='eval'),'<arithmetic>','eval') for e in d['expressions']]
def rhs(t,x,I,w):
 q=p.copy();q[38]*=1-w*I[1]-(1-w)*I[2];q[41]*=1-I[0]
 env=dict(zip(d['parameter_names'],q));env.update(zip(d['states'],x));env.update(E2=.01,ICI=0,palbo=0)
 return np.array([eval(c,{'__builtins__':{}},env) for c in codes])
def solve(y,t,I,w):
 s=solve_ivp(lambda t,x:rhs(t,x,I,w),(0,t),y,method='BDF',rtol=1e-8,atol=1e-9,t_eval=[t])
 assert s.success and np.isfinite(s.y).all() and s.y.min()>-1e-7
 return s.y[:,-1]
y=np.ones(14);y[[2,5]]=0;y=solve(y,1000,[0,0,0],.5);y[[2,5]]=0;y[-1]=1
out=Path(__file__).parent/'results_v2';out.mkdir(exist_ok=True)
def save(name,header,rows):
 with (out/name).open('w') as f:
  z=csv.writer(f);z.writerow(header);z.writerows(rows)
rows=[]
for w in np.linspace(0,1,11):
 for a in [.1,.25,.5,.75,.9,.99]:
  for k in range(3):
   I=np.zeros(3);I[k]=a;x=solve(y,168,I,w);rows.append([w,a,k+2 if k==0 else k*2+2,x[-1],x[12]/y[12]])
save('single_kinase.csv',['w4','inhibition','CDK','cell_fold','ppRb_fold'],rows)
# Independent uniform scenario inputs; rank correlations are screening, not Sobol indices.
u=qmc.Sobol(4,scramble=True,seed=2027).random_base2(8)
Y=np.array([[x[-1],x[12]/y[12]] for x in (solve(y,168,a[:3],a[3]) for a in u)])
save('global_samples.csv',['I2','I4','I6','w4','cell_fold','ppRb_fold'],np.c_[u,Y])
save('rank_sensitivity.csv',['input','output','spearman_rho'],[[n,o,float(spearmanr(u[:,i],Y[:,j]).statistic)] for i,n in enumerate(['I2','I4','I6','w4']) for j,o in enumerate(['cell_fold','ppRb_fold'])])
# Equal effective D flux implies identical trajectories regardless of individual inhibition.
a=solve(y,168,[.4,.8,.2],.5);b=solve(y,168,[.4,.5,.5],.1)
err=float(np.max(abs(a-b)));assert err<1e-7
(out/'status.json').write_text(json.dumps(dict(single_rows=len(rows),global_rows=len(u),equivalent_flux_max_abs_error=err,structural_identifiability='Only weighted combined CDK4/6 inhibition is observable in this model without additional constraints or target-specific perturbations.',calibrated=False,validated=False),indent=2))
