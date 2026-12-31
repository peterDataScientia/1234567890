"""Reduced observation model feasibility audit, not full ODE calibration."""
import numpy as np
from scipy.optimize import least_squares
from pathlib import Path
import csv,json
base=Path(__file__).parent
data=list(csv.DictReader((base/'experimental_audit_v1/knockdown_brdu.csv').open()))
dose=np.array([float(r['palbociclib_nM']) for r in data])
y=np.array([float(r['mean']) for r in data])
k4=np.array(['siCDK4' in r['knockdown'] for r in data])
k6=np.array(['siCDK6' in r['knockdown'] for r in data])
# Effective residual D flux; empirical BrdU power observation model.
# RNAi efficiencies are unknown, not measured. Palbo effective potency is cellular proxy.
def pred(w,p):
 e4,e6,logK,h,floor=p
 a=(w*(1-e4*k4)+(1-w)*(1-e6*k6))/(1+dose/np.exp(logK))
 return floor+(1-floor)*a**h
lo=[0,0,np.log(1),.1,0];hi=[1,1,np.log(10000),10,.1]
out=base/'calibration_v3';out.mkdir(exist_ok=True)
rows=[];fits=[]
for w in np.linspace(0,1,101):
 candidates=[least_squares(lambda p:pred(w,p)-y,[e,e,np.log(100),h,.01],bounds=(lo,hi),max_nfev=1000) for e in [.5,.9] for h in [1,3]]
 r=min(candidates,key=lambda r:np.sum(r.fun**2))
 rows.append([w,*r.x,np.sum(r.fun**2),np.sqrt(np.mean(r.fun**2)),r.success]);fits.append(r.x)
i=int(np.argmin([r[-3] for r in rows]));w=rows[i][0];p=fits[i]
def save(name,header,rows):
 with (out/name).open('w') as f:
  z=csv.writer(f);z.writerow(header);z.writerows(rows)
save('profile.csv',['w4','eff4','eff6','logK_nM','power','floor','SSE','RMSE','converged'],rows)
save('predictions.csv',['knockdown','dose_nM','observed','predicted'],[[r['knockdown'],d,v,z] for r,d,v,z in zip(data,dose,y,pred(w,p))])
# Descriptive tolerance, not confidence interval; no replicate variance available.
near=[r[0] for r in rows if r[-2]<=rows[i][-2]+.01]
(out/'status.json').write_text(json.dumps(dict(best_grid_w4=w,rmse=rows[i][-2],near_optimal_w4_range=[min(near),max(near)],rmse_tolerance=.01,parameters=p.tolist(),all_converged=all(bool(r[-1]) for r in rows),observations=len(y),full_ode_calibrated=False,independent_validation=False,interpretation='Reduced empirical BrdU observation model only; unknown RNAi efficiency confounds weight; range is descriptive, not CI.'),indent=2))
