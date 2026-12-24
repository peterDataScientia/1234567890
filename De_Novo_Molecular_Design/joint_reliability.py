from pathlib import Path
import json
import numpy as np,pandas as pd
from qsar_engine import CDKEngine
ROOT=Path(__file__).resolve().parent
def main():
    out=ROOT/'reliability_outputs';out.mkdir(exist_ok=True)
    src=ROOT/'feasibility_outputs'
    d=pd.read_csv(src/'observed_profiles.csv')
    p=pd.read_csv(src/'training_predicted_profiles.csv')
    targets=['CDK2','CDK4','CDK6']
    complete=d[d.observed_complete].copy()
    pred=CDKEngine().predict(complete.SMILES.tolist())
    c=complete.merge(pred,on='SMILES',validate='one_to_one')
    for t in targets:
        c[t+'_error']=c[t+'_pIC50']-c[t+'_observed']
    c['margin_error']=c.selectivity_margin-c.observed_margin
    c['predicted_selective']=(c.dual_pIC50>=6)&(c.selectivity_margin>=1)
    c['n_heldout']=c[[t+'_heldout' for t in targets]].astype(int).sum(axis=1)
    c.to_csv(out/'complete_profiles.csv',index=False)
    rows=[]
    for n in range(4):
        q=c[c.n_heldout==n]
        rows.append(dict(n_heldout=n,n=len(q),observed_selective=int(q.observed_selective.sum()),predicted_selective=int(q.predicted_selective.sum()),false_positive=int((q.predicted_selective&~q.observed_selective).sum()),margin_RMSE=float(np.sqrt(np.mean(q.margin_error**2))) if len(q) else None,margin_MAE=float(q.margin_error.abs().mean()) if len(q) else None,margin_bias=float(q.margin_error.mean()) if len(q) else None))
    pd.DataFrame(rows).to_csv(out/'joint_metrics_by_holdout.csv',index=False)
    target_rows=[]
    for t in targets:
        for held in [False,True]:
            q=c[c[t+'_heldout']==held];e=q[t+'_error']
            target_rows.append(dict(target=t,heldout=held,n=len(q),RMSE=float(np.sqrt(np.mean(e**2))) if len(q) else None,MAE=float(e.abs().mean()) if len(q) else None,bias=float(e.mean()) if len(q) else None))
    pd.DataFrame(target_rows).to_csv(out/'target_metrics.csv',index=False)
    s=p[p.point].merge(d,on='SMILES',how='left',validate='one_to_one')
    s['n_measured']=s[[t+'_observed' for t in targets]].notna().sum(axis=1)
    s['evidence_status']=np.where(s.n_measured==3,np.where(s.observed_selective,'observed_selective','observed_not_selective'),'incomplete_activity_profile')
    s.to_csv(out/'predicted_selective_evidence.csv',index=False)
    report=dict(complete_n=len(c),joint_metrics=rows,target_metrics=target_rows,training_selective_n=len(s),evidence_counts=s.evidence_status.value_counts().to_dict(),measured_counts=s.n_measured.value_counts().to_dict(),note='No positive observed complete profiles; sensitivity cannot be estimated. Only n_heldout=3 is joint heldout.')
    print('AUDIT '+json.dumps(report),flush=True)
    (out/'audit.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
