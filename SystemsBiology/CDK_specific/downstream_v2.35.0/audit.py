import ast,json,numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, nnls
from scipy.interpolate import PchipInterpolator
from he2020 import load_model
from pathlib import Path
d=load_model().data
p=np.array(d['parameters']); names=d['parameter_names']
E_IDX=names.index('k_cyclinE'); D_IDX=names.index('k_RbcyclinD1'); C_IDX=names.index('k_RbcyclinE')
assert (D_IDX,C_IDX)==(38,41)
codes=[compile(ast.parse(' '.join(e.split()),mode='eval'),'<arithmetic>','eval') for e in d['expressions']]
# Figure 1B provisional preview estimates, day 8,10,12.
# CAMA parental day 12 excluded by reading tolerance.
data={'MCF-7':[[389610.3896,1233766.2338,4253246.7532],[162337.6623,519480.5195,1168831.1688],[389610.3896,1071428.5714,3993506.4935]],'T47D':[[29545.4545,43636.3636,60000],[12727.2727,17272.7273,19090.9091],[33636.3636,50909.0909,62272.7273]],'CAMA-1':[[519480.5195,1201298.7013,None],[None,357142.8571,844155.8442],[487012.9870,1168831.1688,4220779.2208]]}
# Fixed hypothetical 90% D-flux inhibition, not inferred occupancy.
# Fit resistant cyclin E and CDK2 multipliers only; parental unchanged.
def solve(q,resistant,treated,method='BDF',activity=False,reset=None):
    z=p.copy()
    if mode!='original': z[names.index('k_carrying')]=np.exp(q[2])
    if resistant:
        z[E_IDX]*=np.exp(q[0]);z[C_IDX]*=np.exp(q[1])
    def integrate(y,z,t,pre=False,withdraw=False):
        def rhs(t,x):
            env=dict(zip(names,z));env.update(zip(d['states'],np.maximum(x,0)));env.update(E2=.01,ICI=0,palbo=0)
            if withdraw:
                env[names[D_IDX]]=z[D_IDX]*(1-.9*np.exp(-t/np.exp(q[5])))
            out=np.array([eval(v,{'__builtins__':{}},env) for v in codes])
            if mode in ['gompertz','exponential','transition_proxy']:
                N=max(x[-1],1e-12); P=max(x[12],0); h=env['p_proppRb_2']; f=P**h/(env['p_proppRb_1']**h+P**h)
                rate=env['k_pro']/1000*(1+env['k_proppRb']*f)
                if mode=='gompertz': out[-1]=rate*N*np.log(env['k_carrying']/N)
                elif mode=='exponential': out[-1]=rate*N
                else: out[-1]=np.log(2)*N/(18+6/max(f,1e-6))*(1-N/env['k_carrying'])
            if pre: out[-1]=0
            return out
        s=solve_ivp(rhs,(0,t[-1]),y,t_eval=t,method=method,rtol=1e-7,atol=1e-9)
        if not s.success: raise RuntimeError(s.message)
        return s.y
    y=np.ones(14);y[[2,5]]=0
    pre_z=z.copy()
    if resistant: pre_z[D_IDX]*=.1
    y=integrate(y,pre_z,[1000],pre=True)[:,-1];y[[2,5]]=0;y[-1]=1
    if reset is not None:
        # Transfer phosphorylated Rb into unphosphorylated pool, conserving total Rb.
        ids=[d['states'].index(n) for n in ['Rb','pRb','ppRb']]
        removed=(1-reset)*y[ids[1:]].sum()
        y[ids[1:]]*=reset
        y[ids[0]]+=removed
    if treated:z[D_IDX]*=.1
    if activity:
        # Hypothetical post-mitotic reset; not a validated synchronization model.
        for name in ['cyclinD1','cyclinE','cyclinD1p21','cyclinEp21']:
            y[d['states'].index(name)]*=np.exp(q[3 if name.startswith('cyclinD') else 4])
    t=np.arange(0,49,4) if activity else np.arange(0,289,2)
    states=integrate(y,z,t,withdraw=resistant and not treated)
    if activity:
        D=np.maximum(states[d['states'].index('cyclinD1')],0)
        E=np.maximum(states[d['states'].index('cyclinE')],0)
        # Candidate delayed activation gate, not an experimentally measured complex.
        gate=1-np.exp(-t/np.exp(q[6]))
        return np.array([z[D_IDX]*D,z[C_IDX]*E*gate])
    return t, np.maximum(states[12],0)
def predict(q):
    return np.array([solve(q,False,False),solve(q,True,True),solve(q,True,False)])
def residual(q,cell):
    pred=predict(q); out=[]
    for a,b in zip(pred,data[cell]):
        b=np.array(b,dtype=float); mask=np.isfinite(b)
        a=a[mask];b=b[mask]
        out.extend(np.log(a[1:]/a[0])-np.log(b[1:]/b[0]))
    obs=np.array(data[cell],dtype=float)
    for i in [1,2]:
        mask=np.isfinite(obs[i]) & np.isfinite(obs[0])
        out.extend(np.log(pred[i,mask]/pred[0,mask])-np.log(obs[i,mask]/obs[0,mask]))
    return np.array(out)
reporters=[["parental","CDK4/6",0,0.4592233009708738],["resistant_WT_CDK46i","CDK4/6",0,0.2184466019417475],["parental","CDK4/6",4,0.587378640776699],["resistant_WT_CDK46i","CDK4/6",4,0.2378640776699029],["parental","CDK4/6",8,0.5990291262135923],["resistant_WT_CDK46i","CDK4/6",8,0.2378640776699029],["parental","CDK4/6",12,0.5990291262135923],["resistant_WT_CDK46i","CDK4/6",12,0.2378640776699029],["resistant_WT_CDK46i","CDK4/6",16,0.2300970873786407],["parental","CDK4/6",20,0.6572815533980583],["resistant_WT_CDK46i","CDK4/6",20,0.245631067961165],["parental","CDK4/6",24,0.641747572815534],["resistant_WT_CDK46i","CDK4/6",24,0.2378640776699029],["parental","CDK4/6",28,0.6339805825242718],["resistant_WT_CDK46i","CDK4/6",28,0.2417475728155339],["parental","CDK4/6",32,0.6495145631067961],["resistant_WT_CDK46i","CDK4/6",32,0.2417475728155339],["parental","CDK4/6",36,0.645631067961165],["resistant_WT_CDK46i","CDK4/6",36,0.245631067961165],["parental","CDK4/6",40,0.6728155339805826],["resistant_WT_CDK46i","CDK4/6",40,0.245631067961165],["parental","CDK4/6",44,0.6922330097087379],["resistant_WT_CDK46i","CDK4/6",44,0.2533980582524271],["parental","CDK4/6",48,0.6533980582524271],["resistant_WT_CDK46i","CDK4/6",48,0.2495145631067961],["parental","CDK2",0,0.6545454545454545],["resistant_WT_CDK46i","CDK2",0,0.8636363636363638],["parental","CDK2",4,0.8636363636363638],["resistant_WT_CDK46i","CDK2",4,0.9636363636363636],["parental","CDK2",8,0.990909090909091],["resistant_WT_CDK46i","CDK2",8,0.981818181818182],["resistant_WT_CDK46i","CDK2",12,0.9545454545454546],["parental","CDK2",16,1.1818181818181817],["resistant_WT_CDK46i","CDK2",16,0.9272727272727274],["parental","CDK2",20,1.2272727272727273],["resistant_WT_CDK46i","CDK2",20,0.9],["parental","CDK2",24,1.1545454545454548],["resistant_WT_CDK46i","CDK2",24,0.8727272727272728],["parental","CDK2",28,1.0909090909090908],["resistant_WT_CDK46i","CDK2",28,0.8545454545454545],["parental","CDK2",32,1.1545454545454548],["resistant_WT_CDK46i","CDK2",32,0.8545454545454545],["parental","CDK2",36,1.2272727272727273],["resistant_WT_CDK46i","CDK2",36,0.8636363636363638],["parental","CDK2",40,1.272727272727273],["resistant_WT_CDK46i","CDK2",40,0.8818181818181818],["parental","CDK2",44,1.2636363636363637],["resistant_WT_CDK46i","CDK2",44,0.8818181818181818],["parental","CDK2",48,1.190909090909091],["resistant_WT_CDK46i","CDK2",48,0.8636363636363638]]
assert len(reporters)>40
def activity_res(q,method='BDF'):
    a=[solve(q,False,False,method,True),solve(q,True,True,method,True)]
    out=[]; mappings={}
    for k,name in enumerate(['CDK4/6','CDK2']):
        rr=[r for r in reporters if r[1]==name]
        x=np.array([a[int(r[0]!='parental')][k,int(r[2]/4)] for r in rr])
        y=np.array([r[3] for r in rr])
        # shared nonnegative affine observation proxy, not measured catalytic rate
        scale=max(x.max(),1e-12)
        X=np.column_stack([np.ones(len(x)),x/scale])
        beta,_=nnls(X,y)
        pred=X@beta
        out.append((pred-y)/np.sqrt(len(y))/np.mean(y))
        mappings[name]=dict(n=len(y),rmse=float(np.sqrt(np.mean((pred-y)**2))),observed=y.tolist(),predicted=pred.tolist(),proxy_scale=float(scale),coefficients=beta.tolist())
    return np.concatenate(out),mappings
def joint(q,weight):
    g=residual(q,'MCF-7')
    a,_=activity_res(q)
    return a if weight == -1 else np.r_[g/np.sqrt(len(g)),weight*a]
# Separate signalling trajectories from phase population dynamics.
base=np.log([1.779255596165063,.135335283236613,10,.5852977341263353,.01,27.59102139401006,9.756753754781805])
mode='original'
trajectories=[solve(base,r,t) for r,t in [(False,False),(True,True),(True,False)]]
_,mapping=activity_res(base)
# Illustrative phase durations, not verified Armand measurements.
def phase(q,method='BDF',trajectories=trajectories):
    g1,S,G2,threshold,floor=np.exp(q)
    pred=[]; fractions=[]; balances=[]; durations=[]
    for t,P in trajectories:
        signal=PchipInterpolator(t,P)
        late=float(signal(288)); gate_late=floor+(1-floor)*late/(threshold+late)
        durations.append([g1/gate_late,S,G2])
        def rhs(t,x):
            a=max(float(signal(t)),0); gate=floor+(1-floor)*a/(threshold+a)
            G,U,V=x
            return [-gate*G/g1+2*V/G2,gate*G/g1-U/S,U/S-V/G2]
        sol=solve_ivp(rhs,(0,288),[.5,.35,.15],t_eval=[0,192,240,288],method=method,rtol=1e-8,atol=1e-10)
        assert sol.success and np.min(sol.y)>=-1e-8
        total=sol.y.sum(axis=0)
        pred.append(total[1:]);fractions.append((sol.y[:,1:]/total[1:]).T.tolist())
        x=sol.y[:,-1];balances.append(abs(sum(rhs(288,x))-x[2]/G2))
    return np.array(pred),fractions,max(balances),np.array(durations)
def err(pred,cell):
    out=[];obs=np.array(data[cell],float)
    for a,b in zip(pred,obs):
        m=np.isfinite(b);a=a[m];b=b[m];out.extend(np.log(a[1:]/a[0])-np.log(b[1:]/b[0]))
    for i in [1,2]:
        m=np.isfinite(obs[i])&np.isfinite(obs[0]);out.extend(np.log(pred[i,m]/pred[0,m])-np.log(obs[i,m]/obs[0,m]))
    return np.array(out)
# Fit phase parameters plus resistant cyclin E, CDK2 flux and withdrawal tau.
# Keep reporter reset and gate fixed to isolate recovery effects.
initial=np.log([6.4340636,14.3714984,7.9247835,.67544592,.00101,1.779255596,.13534,27.5910214])
lo=np.log([3,6,3,.001,.001,.135335283,.135335283,.5])
hi=np.log([48,24,16,100,.99,5,3,168])
target=np.array([[5.5,11.1,6.8],[17.5,12.1,7.0],[5.5,11.8,7.0]])
def evaluate(v,method='BDF'):
    b=base.copy();b[[0,1,5]]=v[5:]
    tr=[solve(b,r,t,method) for r,t in [(False,False),(True,True),(True,False)]]
    pred,frac,bal,dur=phase(v[:5],method,tr)
    ar,mapping=activity_res(b,method)
    return pred,frac,bal,dur,ar,mapping
# Conditional objective profiles, not statistical likelihood confidence intervals.
ref=np.log([6.63994640374923,14.480859947825087,7.9604952131577225,.42199978825088985,.0010000000109400315,.2680075004317522,2.999999882992025,.5000000000004463])
def fun(v):
    pred,_,_,dur,ar,_=evaluate(v)
    g=err(pred,'MCF-7')
    return np.r_[np.log(dur/target).ravel()/3,g/np.sqrt(len(g)),3*ar]
baseline=float(.5*np.sum(fun(ref)**2))
assert abs(baseline-.07135038298482493)<1e-8
q=np.log([6.511774762863232,14.473050158610764,7.9581083370133,.5638718957263814,.001,.6460555445864614,1,.5])
pred,frac,bal,dur,ar,mapping=evaluate(q)
p2,f2,b2,d2,a2,m2=evaluate(q,'Radau')
assert abs(.5*np.sum(fun(q)**2)-.07288991042638085)<1e-8

# Figure 3H/I approximate digitized means; missing points excluded.
# Exploratory bulk proxy, NOT a cell-level detection model.
from scipy.special import expit
times=np.array([2,6,10,14,18,22])
obs=np.array([[92.8,94.6,98.2,np.nan,np.nan,95.5],[7.2,19.8,36.9,60.4,73.9,57.7],[80.2,86.5,95.5,98.2,98.2,93.7]])
eobs=np.array([[28.7,40.9,61.3,64.5,47.9,31.3],[19.8,20.4,37,33.2,40.2,53],[35.7,38.9,55.5,56.8,45.3,35.7]])
b=base.copy(); b[[0,1,5]]=q[5:]
# Compare nested E2F transcript observation models using existing Fig3I means.
# First-cycle entry is a latent model prediction, not a verified Fig3D/E target.
import importlib.util
spec=importlib.util.spec_from_file_location("cohort","SystemsBiology/CDK_specific/cohort_v2.29.0/cohort.py")
cohort=importlib.util.module_from_spec(spec);spec.loader.exec_module(cohort)
tr=[solve(b,r,t,reset=.5) for r,t in [(False,False),(True,True),(True,False)]]
scale=max(max(p) for t,p in tr)
signals=[PchipInterpolator(t,p) for t,p in tr]
g1,S,G2,threshold,floor=np.exp(q[:5])
cs=[cohort.simulate(lambda t:floor+(1-floor)*max(float(f(t)),0)/(threshold+max(float(f(t)),0)),g1=g1,s=S,g2=G2) for f in signals]
entry=[PchipInterpolator(c["time"],c["entered_S"]) for c in cs]
# Existing digitized Figure 3D means; missing points excluded.
# Unstratified cohort proxy comparison, not conditional cohort validation.
obsS=np.array([[np.nan,26.2,91.5,np.nan,36.2,8.0],[0,0,1.6,16.1,46.3,50.3],[np.nan,36.2,91.5,np.nan,34.2,10.1]])
mask=np.isfinite(obsS)
rows=[]
for nstage in [1,2,4,8,16]:
    pred=[]
    for f in signals:
        def rhs(t,y):
            p=max(float(f(t)),0)
            gate=floor+(1-floor)*p/(threshold+p)
            flux=nstage*gate/g1*y[:nstage]
            dy=np.zeros(nstage+3)
            dy[0]=-flux[0]
            dy[1:nstage]=flux[:-1]-flux[1:]
            dy[nstage]=flux[-1]-y[nstage]/S
            dy[nstage+1]=y[nstage]/S-y[nstage+1]/G2
            dy[nstage+2]=y[nstage+1]/G2
            return dy
        y0=np.zeros(nstage+3);y0[0]=1
        sol=solve_ivp(rhs,(0,22),y0,t_eval=times,method="BDF",rtol=1e-9,atol=1e-11)
        assert sol.success and np.min(sol.y)>-1e-8 and np.max(abs(sol.y.sum(axis=0)-1))<1e-7
        pred.append(100*sol.y[nstage])
    pred=np.array(pred)
    row=dict(stages=nstage,rmse=float(np.sqrt(np.mean((pred-obsS)[mask]**2))),condition_rmse=[float(np.sqrt(np.mean((p[m]-o[m])**2))) for p,o,m in zip(pred,obsS,mask)],pred=pred.tolist())
    rows.append(row);print(json.dumps(row),flush=True)
assert abs(rows[0]["rmse"]-24.726670410530485)<.01
Path("report").mkdir(exist_ok=True)
Path("report/erlang.json").write_text(json.dumps(dict(scope="Exploratory fixed-parameter G1 transit-chain sensitivity against previously entered provisional Fig3D estimates; source values and cohort equivalence unverified; no refit or independent validation",rows=rows),indent=2))
