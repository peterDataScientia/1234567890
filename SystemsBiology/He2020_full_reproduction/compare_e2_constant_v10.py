from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
b=Path('SystemsBiology/He2020_full_reproduction');o=b/'results/e2_constant_v10'
ref=pd.read_csv(b/'figure_reference_v9/figure8_vector_reference.csv')
ref=ref[ref.regimen=='alternate_E2dep_palbo'].copy();assert len(ref)==177
new=pd.read_csv(o/'trajectories.csv');assert len(new)==8*61
old=pd.read_csv(b/'results/longterm_diagnostic_v9/trajectories.csv')
old=old[(old.regimen=='alternate_E2dep_palbo')&old.variant.isin(['exponential_phase','exponential_global'])]
t=pd.concat([old,new],ignore_index=True);assert len(t)==16*61
l=t.melt(id_vars=['vector','variant','regimen','day'],value_vars=['cell','cyclinD1_total','ppRb'],var_name='observable',value_name='prediction')
d=l.merge(ref,on=['regimen','observable','day'],validate='many_to_one');assert len(d)==177*16
d['error']=d.prediction-d.reference;d['within_stroke']=d.error.abs()<=d.half_stroke_resolution
d.to_csv(o/'pointwise.csv',index=False)
q=d.groupby(['vector','variant','observable']).agg(n=('error','size'),rmse=('error',lambda x:np.sqrt(np.mean(x*x))),mae=('error',lambda x:np.mean(abs(x))),within_stroke=('within_stroke','mean')).reset_index()
q.to_csv(o/'metrics.csv',index=False)
for vector in ('nominal','set271','set36','set76'):
 f,ax=plt.subplots(1,3,figsize=(12,4))
 for obs,a in zip(['cell','cyclinD1_total','ppRb'],ax):
  for variant,z in t[t.vector==vector].groupby('variant'):a.plot(z.day,z[obs],label=variant)
  z=ref[ref.observable==obs];a.scatter(z.day,z.reference,c='black',s=9,label='PDF vector path')
  if obs=='cell':a.set_ylim(0,60)
  a.set(title=obs,xlabel='Day')
 ax[0].legend(fontsize=7);f.suptitle(vector+' — Figure 8b diagnostic; no fitting');f.tight_layout();f.savefig(o/f'{vector}_figure8b.png',dpi=150);plt.close(f)
print(q[q.vector=='nominal'].to_string(index=False))
(o/'REPORT.md').write_text("""# Figure 8b constant estrogen diagnostic v10
Two predeclared hypotheses use the unchanged deposited E2dep1 (pre-exchange) or E2dep2 (post-exchange) concentration throughout each estrogen-deprivation phase. The medium-change switch is disabled only for these diagnostic phases. E2 repletion, palbociclib dose, 7-day alternating schedule, resistance equations, initial state, and all parameter values are frozen. Both use the v9 uncapped long-term hypothesis. The original phase and global clock exponential results are included as comparators.

The 177 independently extracted plotted points are descriptive reconstruction references, not independent experimental validation. No concentration is optimized to those points. If a hypothesis agrees, it is a plausible numerical reconstruction rather than proof of undocumented author code. Original model, data, prior outputs, and locked holdouts are unchanged. Graphical stroke resolution is not biological uncertainty.
""")
