"""Audit Caco-2 numerical convention against public TDC dataset."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
from tdc.single_pred import ADME
from admet_ai import ADMETModel
ROOT=Path(__file__).resolve().parent
def main():
    d=ADME(name="Caco2_Wang").get_data()
    d=d.dropna(subset=["Drug","Y"]).sample(n=min(100,len(d)),random_state=2026)
    p=ADMETModel().predict(smiles=d.Drug.tolist())
    y=d.Y.to_numpy(float);x=p["Caco2_Wang"].to_numpy(float)
    assert len(x)==len(y) and np.isfinite(x).all() and np.isfinite(y).all()
    errors={str(k):float(np.mean(np.abs(x+k-y))) for k in [-6,0,6]}
    best=min(errors,key=errors.get)
    report={"n":len(y),"observed_range":[float(y.min()),float(y.max())],"predicted_range":[float(x.min()),float(x.max())],"MAE_by_prediction_offset":errors,"best_offset":best,"numerical_alignment":best=="0" and errors["0"]<1,"physical_units":"REQUIRES_SOURCE_CONFIRMATION","note":"Training dataset overlap possible; this is scale alignment, not independent validation."}
    out=ROOT/"caco2_audit_outputs";out.mkdir(exist_ok=True)
    pd.DataFrame({"SMILES":d.Drug.to_numpy(),"observed":y,"predicted":x}).to_csv(out/"caco2_alignment.csv",index=False)
    (out/"audit.json").write_text(json.dumps(report,indent=2));print("AUDIT",json.dumps(report),flush=True)
if __name__=="__main__":main()
