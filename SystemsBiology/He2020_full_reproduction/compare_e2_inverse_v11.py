from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
b=Path('SystemsBiology/He2020_full_reproduction');o=b/'results/e2_inverse_v11'
s=pd.read_csv(o/'fit_summary.csv').iloc[0]
assert s.fit_points==118 and s.lower_uM<=s.effective_E2_uM<=s.upper_uM and s.exitflag>0
pred=pd.read_csv(o/'predictions_frozen.csv');assert len(pred)==61
ref=pd.read_csv(b/'figure_reference_v9/figure8_vector_reference.csv')
ref=ref[ref.regimen=='alternate_E2dep_palbo'].copy();assert len(ref)==177
# Cell number is evaluated only here, after the molecular optimization is frozen.
d=pred.melt(id_vars='day',value_vars=['cell','cyclinD1_total','ppRb'],var_name='observable',value_name='prediction').merge(ref,on=['day','observable'],validate='one_to_one')
assert len(d)==177
d['role']=np.where(d.observable=='cell','prediction_only','molecular_fit')
d['error']=d.prediction-d.reference;d['within_stroke']=d.error.abs()<=d.half_stroke_resolution
d.to_csv(o/'pointwise.csv',index=False)
q=d.groupby(['observable','role']).agg(n=('error','size'),rmse=('error',lambda x:np.sqrt(np.mean(x*x))),mae=('error',lambda x:np.mean(abs(x))),within_stroke=('within_stroke','mean')).reset_index()
prior=pd.read_csv(b/'results/e2_constant_v10/metrics.csv')
prior=prior[(prior.vector=='nominal')&(prior.variant=='constant_post_exchange')][['observable','rmse']].rename(columns={'rmse':'v10_rmse'})
q=q.merge(prior,on='observable',validate='one_to_one');q['rmse_reduction_pct']=100*(1-q.rmse/q.v10_rmse)
q.to_csv(o/'metrics.csv',index=False)
fig,axes=plt.subplots(1,3,figsize=(12,4))
for obs,a in zip(['cell','cyclinD1_total','ppRb'],axes):
 z=d[d.observable==obs];a.plot(pred.day,pred[obs],label='frozen v11 prediction');a.scatter(z.day,z.reference,s=9,c='black',label='published PDF curve')
 a.set(title=obs+(' (not fitted)' if obs=='cell' else ' (fitted)'),xlabel='Day')
axes[0].legend(fontsize=7);fig.tight_layout();fig.savefig(o/'figure8b_inverse.png',dpi=170);plt.close(fig)
print(s.to_string());print(q.to_string(index=False))
cell=q[q.observable=='cell'].iloc[0]
(o/'REPORT.md').write_text(f"""# He2020 Figure 8b inverse reconstruction v11

The 59 deposited nominal vector entries are unchanged. A single effective constant E2 input, bounded by the deposited pre-exchange and post-exchange concentrations, was estimated in log space using equal-weighted mean squared errors of the 59 Cyclin D1 and 59 RB1-pp digitized observations. No cell-number curve enters the optimizer. The treatment schedule, initial conditions, Eq40–41, resistance coefficients, and v9 exponential long-term-growth hypothesis remain unchanged. The concentration is a reconstructed effective input, not a new independently measured or clinically validated parameter.

- Bounds: {s.lower_uM:.9g} to {s.upper_uM:.9g} uM.
- Estimated effective concentration: {s.effective_E2_uM:.9g} uM.
- Molecular MSE: {s.molecular_mse:.8g}.
- Objective evaluations: {int(s.objective_evaluations)}.
- Cell number prediction-only RMSE (59 plotted points): {cell.rmse:.6g}; v10 {cell.v10_rmse:.6g}.

This is a conditional prediction against the paper's plotted simulation, NOT independent experimental validation. The cell curve is not fit, but shares the same original model and experiment context. The updated growth and E2 protocols remain diagnostic hypotheses, not verified original author code. Figure 8a and 8c v9 are unchanged; the original calibration, 400-entry cohort, and all locked MSc holdouts remain unchanged. No assertion of full exact reproduction or successful original genetic-algorithm recovery.
""")
