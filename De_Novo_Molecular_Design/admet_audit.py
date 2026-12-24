"""Stage 14C: audit pretrained ADMET-AI endpoint availability and candidate predictions."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
from admet_ai import ADMETModel
ROOT=Path(__file__).resolve().parent
def main():
    d=pd.read_csv(ROOT/"novelty_outputs/candidate_novelty.csv")
    model=ADMETModel()
    p=model.predict(smiles=d.SMILES.tolist())
    assert isinstance(p,pd.DataFrame) and len(p)==len(d)
    endpoints=["HIA_Hou","Solubility_AqSolDB","Caco2_Wang","hERG","AMES","DILI","CYP3A4_Veith","CYP2D6_Veith","CYP2C9_Veith"]
    available=[k for k in endpoints if k in p.columns]
    missing=[k for k in endpoints if k not in p.columns]
    out=ROOT/"admet_outputs";out.mkdir(exist_ok=True)
    p=p.reset_index(drop=True)
    pd.concat([d[["SMILES"]].reset_index(drop=True),p],axis=1).to_csv(out/"candidate_admet.csv",index=False)
    stats={}
    for k in available:
        a=pd.to_numeric(p[k],errors="coerce").to_numpy()
        stats[k]={"finite":int(np.isfinite(a).sum()),"min":float(np.nanmin(a)),"max":float(np.nanmax(a)),"median":float(np.nanmedian(a))}
    report={"n":len(d),"available":available,"missing":missing,"all_columns":list(p.columns),"stats":stats,"reward_status":"NOT_CALIBRATED","endpoint_validation":"PENDING"}
    (out/"admet_audit.json").write_text(json.dumps(report,indent=2))
    print("AUDIT",json.dumps(report),flush=True)
if __name__=="__main__":main()
