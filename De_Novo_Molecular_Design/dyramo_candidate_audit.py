import json
from pathlib import Path
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parent
def main():
    out=ROOT/'dyramo_candidate_outputs';out.mkdir(exist_ok=True)
    rows=[]
    for f in sorted((ROOT/'dyramo_outputs').glob('D[1-4]_*_*.csv')):
        d=pd.read_csv(f)
        if 'dynamic_AD' not in d:continue
        q=d[(d.dual_pIC50>=6)&(d.selectivity_margin>=1)&d.dynamic_AD&d.novel_known&d.property_screen_pass].copy()
        q['run']=f.stem;rows.append(q)
    assert len(rows)==36,len(rows)
    d=pd.concat(rows,ignore_index=True)
    d['dual_lower']=np.minimum(d.CDK2_pIC50-1.7527680564,d.CDK4_pIC50-1.3342881651)
    d['conservative_margin']=d.dual_lower-d.CDK6_pIC50-1.3002875743
    d['conservative_fold']=10**d.conservative_margin
    d['robust']=(d.dual_lower>=6)&(d.conservative_margin>=1)
    for t in ['CDK2','CDK4','CDK6']:d[t+'_IC50_nM']=10**(9-d[t+'_pIC50'])
    d.to_csv(out/'qualified_candidates.csv',index=False)
    print('AUDIT '+d.to_json(orient='records'),flush=True)
if __name__=='__main__':main()
