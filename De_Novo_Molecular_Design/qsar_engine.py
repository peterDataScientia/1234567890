"""Baseline CDK SVR inference and historical prediction reproduction."""
from pathlib import Path
import json
import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sklearn.svm import SVR

ROOT = Path(__file__).resolve().parent
TARGETS = ("CDK2", "CDK4", "CDK6")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

class CDKEngine:
    def __init__(self):
        self.models = {}
        for t in TARGETS:
            m = joblib.load(ROOT / "models" / f"{t}_Model.joblib")
            if not isinstance(m, SVR) or m.kernel != "rbf" or m.n_features_in_ != 2048:
                raise ValueError(f"Incompatible baseline model: {t}")
            self.models[t] = m

    def predict(self, smiles):
        smiles = list(smiles)
        if not smiles:
            raise ValueError("No molecules supplied")
        mols = [Chem.MolFromSmiles(str(s)) for s in smiles]
        if any(m is None or m.GetNumAtoms() == 0 for m in mols):
            raise ValueError("Invalid or empty molecule")
        X = np.stack([GEN.GetFingerprintAsNumPy(m) for m in mols])
        out = pd.DataFrame({"SMILES": [Chem.MolToSmiles(m, isomericSmiles=True) for m in mols]})
        for t, m in self.models.items():
            out[t + "_pIC50"] = m.predict(X)
        out["dual_pIC50"] = out[["CDK2_pIC50", "CDK4_pIC50"]].min(axis=1)
        out["selectivity_margin"] = out.dual_pIC50 - out.CDK6_pIC50
        out["joint_selectivity_fold"] = 10.0 ** out.selectivity_margin
        if not np.isfinite(out.select_dtypes(include="number").to_numpy()).all():
            raise ValueError("Nonfinite prediction")
        return out

def audit():
    engine = CDKEngine()
    report = {}
    for t in TARGETS:
        d = pd.read_csv(ROOT / "data" / f"{t}_test_predictions.csv")
        if d.empty or not np.isfinite(d.predicted).all():
            raise ValueError(f"Invalid reference predictions: {t}")
        p = engine.predict(d.SMILES)[t + "_pIC50"].to_numpy()
        delta = p - d.predicted.to_numpy()
        report[t] = {"n": len(d), "max_abs_error": float(np.max(np.abs(delta))),
                     "rmse_reproduction": float(np.sqrt(np.mean(delta**2))),
                     "pass": bool(np.allclose(p, d.predicted, atol=1e-5, rtol=0))}
    print(json.dumps(report, indent=2))
    out = ROOT / "data" / "prepared"
    out.mkdir(parents=True, exist_ok=True)
    (out / "qsar_audit.json").write_text(json.dumps(report, indent=2))
    if not all(x["pass"] for x in report.values()):
        raise RuntimeError("Historical prediction reproduction failed")

if __name__ == "__main__":
    audit()
