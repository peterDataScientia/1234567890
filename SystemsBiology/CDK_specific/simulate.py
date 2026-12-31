"""He2020-derived flux partition, exploratory not calibrated."""
import ast,json,csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from he2020 import load_model
d=load_model().data
p=np.array(d['parameters'])
codes=[compile(ast.parse(' '.join(e.split()),mode='eval'),'<arithmetic>','eval') for e in d['expressions']]
def rhs(t,x,I=(0,0,0),w=.5):
    q=p.copy()
    q[38]*=w*(1-I[1])+(1-w)*(1-I[2])
    q[41]*=1-I[0]
    env=dict(zip(d['parameter_names'],q));env.update(zip(d['states'],x));env.update(E2=.01,ICI=0,palbo=0)
    return np.array([eval(c,{'__builtins__':{}},env) for c in codes])
def solve(y,t,I,w,method='BDF'):
    s=solve_ivp(lambda t,x:rhs(t,x,I,w),(0,t),y,method=method,rtol=1e-8,atol=1e-9,t_eval=[t])
    assert s.success and np.isfinite(s.y).all() and s.y.min()>-1e-7
    return s.y[:,-1]
y=np.ones(14);y[[2,5]]=0
y=solve(y,1000,(0,0,0),.5);y[[2,5]]=0;y[-1]=1
baseline=load_model().simulate(days=7)['cell'][-1]
assert abs(solve(y,168,(0,0,0),.5)[-1]-baseline)<.002
rows=[]
for w in np.linspace(0,1,11):
 for strength in [.25,.5,.75,.9,.99]:
    for name,I in [('untreated',(0,0,0)),('CDK46',(0,strength,strength)),('CDK246',(strength,strength,strength)),('CDK24',(strength,strength,0))]:
        assert abs(sum((rhs(0,y,I,w)-rhs(0,y)) [10:13]))<1e-10
        a=solve(y,168,I,w);b=solve(y,168,I,w,'Radau')
        assert np.max(abs(a-b))<.002
        rows.append([w,strength,name,*I,a[-1],a[12]/y[12],np.max(abs(a-b))])
out=Path(__file__).parent/'results';out.mkdir(exist_ok=True)
with (out/'sensitivity.csv').open('w') as f:
    writer=csv.writer(f);writer.writerow(['w4','inhibition','scenario','I2','I4','I6','day7_cell_fold','day7_ppRb_fold','solver_max_abs_difference']);writer.writerows(rows)
(out/'status.json').write_text(json.dumps({'rows':len(rows),'baseline':baseline,'tests':'PASS','calibrated':False,'mode':'direct flux inhibition, no native palbociclib binding'},indent=2))
print('PASS',len(rows))
