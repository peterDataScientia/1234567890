"""Exploratory ADMET desirability; scores are not calibrated safety probabilities."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
WEIGHTS={"HIA_Hou":.05,"Solubility_AqSolDB":.15,"CYP3A4_Veith":.10,"CYP2D6_Veith":.05,"CYP2C9_Veith":.05,"hERG":.20,"AMES":.15,"DILI":.25}
def score(d):
    d=d.copy()
    assert np.isclose(sum(WEIGHTS.values()),1)
    for k in WEIGHTS:
        x=pd.to_numeric(d[k],errors="raise").to_numpy()
        if not np.isfinite(x).all():raise ValueError(k)
        if k=="Solubility_AqSolDB":v=1/(1+np.exp(-np.clip(x+4,-60,60)))
        else:
            if ((x<0)|(x>1)).any():raise ValueError(k)
            v=x if k=="HIA_Hou" else 1-x
        d["des_"+k]=v
    d["ADMET_desirability"]=sum(w*d["des_"+k] for k,w in WEIGHTS.items())
    return d
def main():
    d=pd.read_csv(ROOT/"admet_outputs/candidate_admet.csv")
    a=score(d)
    for k in WEIGHTS:
        b=d.iloc[:1].copy()
        b[k]=b[k]+.1 if k=="Solubility_AqSolDB" else (1 if k=="HIA_Hou" else 0)
        assert score(b).ADMET_desirability.iloc[0]>=a.ADMET_desirability.iloc[0]-1e-12
    out=ROOT/"admet_desirability_outputs";out.mkdir(exist_ok=True)
    a.to_csv(out/"candidate_desirability.csv",index=False)
    report={"n":len(a),"weights":WEIGHTS,"min":float(a.ADMET_desirability.min()),"median":float(a.ADMET_desirability.median()),"max":float(a.ADMET_desirability.max()),"excluded":["Caco2_Wang"],"solubility_midpoint":-4,"status":"EXPLORATORY","monotonicity":"PASS"}
    (out/"desirability_audit.json").write_text(json.dumps(report,indent=2))
    print("AUDIT",json.dumps(report),flush=True)
    env=ROOT/"admet_environment.txt"
    if env.exists():
        print("ENV",*[x for x in env.read_text().splitlines() if x.lower().startswith(("admet-ai==","chemprop==","torch==","rdkit=="))],sep="\n")
if __name__=="__main__":main()
