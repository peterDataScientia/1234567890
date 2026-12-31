from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
b=Path('SystemsBiology/He2020_full_reproduction');o=b/'results/longterm_diagnostic_v9'
r=pd.read_csv(b/'figure_reference_v9/figure8_vector_reference.csv')
t=pd.read_csv(o/'trajectories.csv')
assert len(r)==687 and len(t)==64*61
assert not r.duplicated(['regimen','observable','day']).any()
l=t.melt(id_vars=['vector','variant','regimen','day'],value_vars=['cell','cyclinD1_total','ppRb'],var_name='observable',value_name='prediction')
d=l.merge(r,on=['regimen','observable','day'],validate='many_to_one')
assert len(d)==len(r)*16
d['error']=d.prediction-d.reference
d['within_half_stroke']=d.error.abs()<=d.half_stroke_resolution
d.to_csv(o/'pointwise.csv',index=False)
q=d.groupby(['vector','variant','regimen','observable']).agg(n=('error','size'),rmse=('error',lambda x:np.sqrt(np.mean(x*x))),mae=('error',lambda x:np.mean(abs(x))),within_stroke=('within_half_stroke','mean')).reset_index()
q.to_csv(o/'metrics.csv',index=False)
r.groupby(['regimen','observable']).day.agg(['count','min','max']).to_csv(o/'reference_coverage.csv')
for vector in ('nominal','set271','set36','set76'):
 f,ax=plt.subplots(3,4,figsize=(14,9),sharex=True)
 for i,obs in enumerate(['cell','cyclinD1_total','ppRb']):
  for j,reg in enumerate(['continuous_no_resistance','continuous_resistance','alternate_E2dep_palbo','alternate_ICI_palbo']):
   a=ax[i,j];g=t[(t.vector==vector)&(t.regimen==reg)]
   for name,z in g.groupby('variant'):a.plot(z.day,z[obs],label=name,alpha=.8)
   z=r[(r.regimen==reg)&(r.observable==obs)];a.scatter(z.day,z.reference,c='black',s=8,label='published vector path')
   if obs=='cell':a.set_ylim(0,200 if reg=='continuous_resistance' else max(50,1.15*z.reference.max()))
   if i==0:a.set_title(reg)
   if j==0:a.set_ylabel(obs)
   if i==2:a.set_xlabel('Day')
   if i==0 and j==0:a.legend(fontsize=6)
 f.suptitle(vector+' — diagnostic variants, no parameter fit');f.tight_layout();f.savefig(o/f'{vector}_figure8.png',dpi=150);plt.close(f)
print(q[(q.vector=='nominal')&(q.observable=='cell')].to_string(index=False))
(o/'REPORT.md').write_text("""# Long-term Figure 8 audit v9
The supplied main PDF, page 10, is vector artwork. Independent extraction of filled path intersections and hourly switching polygons yields 687 daily points. Repeated continuous resistance panels are not double counted. The continuous resistance cell curve is clipped by the top axis near day 38; no extrapolated reference values are invented. Stroke width is a graphical resolution diagnostic, not experimental uncertainty.

Four prespecified diagnostic variants cross the original Equation 39 logistic growth versus the unconstrained exponential counterpart and a per-deprivation-phase versus global elapsed-time medium-change clock. The 59 numerical parameters, Eq40–41, treatment doses, initial steady state, and seven-day schedule are frozen. The paper states the carrying capacity represents confluence in the seven-day assay, but it does not explicitly document removing the constraint in Figure 8; thus exponential growth is an unverified long-term implementation hypothesis, not a correction to the published equations. Global elapsed time is also an implementation hypothesis. No parameter estimated from these plotted outputs. The original model, source, prior results, and locked holdouts are untouched. Evaluate all diagnostic variants; agreement is not independent patient or experimental validation. 
""")
