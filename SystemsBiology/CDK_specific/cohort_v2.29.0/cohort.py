"""Synthetic first-cycle cohort, no biological calibration."""
import numpy as np
from scipy.integrate import solve_ivp
def simulate(gate, g1=6., s=12., g2=8., times=None, method="BDF"):
    t=np.linspace(0,48,97) if times is None else np.asarray(times,float)
    if min(g1,s,g2)<=0 or t[0]!=0 or np.any(np.diff(t)<=0): raise ValueError("invalid parameters")
    def rhs(t,x):
        a=float(gate(t))
        if not 0<=a<=1: raise ValueError("invalid gate")
        G,S,M,D=x
        return [-a*G/g1,a*G/g1-S/s,S/s-M/g2,M/g2]
    sol=solve_ivp(rhs,(0,t[-1]),[1,0,0,0],t_eval=t,method=method,rtol=1e-9,atol=1e-11)
    if not sol.success: raise RuntimeError(sol.message)
    x=sol.y
    assert np.min(x)>-1e-8 and np.max(abs(x.sum(axis=0)-1))<1e-8
    return dict(time=t,G1=x[0],S=x[1],G2M=x[2],completed=x[3],entered_S=1-x[0])
if __name__=="__main__":
    import json
    from pathlib import Path
    rows=[]
    for a in [0.,.1,.5,1.]:
        r=simulate(lambda t:a); q=simulate(lambda t:a,method="Radau")
        assert np.max(abs(r["G1"]-np.exp(-a*r["time"]/6)))<1e-7
        assert np.min(np.diff(r["entered_S"]))>=-1e-8
        assert np.all(r["entered_S"]>=r["S"]-1e-8)
        delta=max(np.max(abs(r[k]-q[k])) for k in r)
        assert delta<1e-7
        rows.append(dict(gate=a,entered_S_24h=float(r["entered_S"][48]),S_24h=float(r["S"][48]),completed_48h=float(r["completed"][-1]),solver_delta=float(delta)))
    Path("report").mkdir(exist_ok=True)
    Path("report/cohort.json").write_text(json.dumps(rows,indent=2))
    print(json.dumps(rows))
