"""Evaluate frozen baseline generator at fixed temperatures and seeds."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import torch
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import QED, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Contrib.SA_Score import sascorer
from rnn_inference import load_generator, generate
from qsar_engine import CDKEngine

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "evaluation_outputs"
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
def main():
    torch.set_num_threads(2)
    RDLogger.DisableLog("rdApp.error")
    model = load_generator(ROOT/"training_outputs"/"CDK_generator.trained.pt")
    engine = CDKEngine()
    known = pd.read_csv(ROOT/"data/prepared/all_known_compounds.csv")
    known_ids = set(known.identity)
    known_scaffolds = set(known.scaffold.dropna())
    train = pd.read_csv(ROOT/"data/prepared/generator_train.csv")
    train_ids = set(train.identity)
    OUT.mkdir(exist_ok=True)
    summary = []
    for temp in (0.8, 1.0, 1.2):
        for seed in (2026, 2027, 2028):
            samples, stats = generate(model,count=1000,max_length=200,temperature=temp,seed=seed)
            smiles = [s for _,s in samples if Chem.MolFromSmiles(s).GetNumAtoms()>0]
            empty = stats["unique_valid"]-len(smiles)
            # Empty strings are invalid; the sampler is patched to reject them before deduplication.
            assert empty == 0
            valid = len(smiles)+stats["duplicates"]
            row = dict(temperature=temp,seed=seed,requested=1000,valid=valid,unique=len(smiles),
                       validity=valid/1000,uniqueness=len(smiles)/valid if valid else 0,
                       unfinished=stats["unfinished"],invalid=stats["invalid"])
            if smiles:
                d = engine.predict(smiles)
                mols = [Chem.MolFromSmiles(s) for s in d.SMILES]
                ids = [Chem.MolToSmiles(m,isomericSmiles=False) for m in mols]
                d["novel_known"] = [s not in known_ids for s in ids]
                d["novel_train"] = [s not in train_ids for s in ids]
                d["scaffold"] = [MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in mols]
                d["novel_scaffold"] = [bool(s) and s not in known_scaffolds for s in d.scaffold]
                d["QED"] = [QED.qed(m) for m in mols]
                d["SA_score"] = [sascorer.calculateScore(m) for m in mols]
                fps = [GEN.GetFingerprint(m) for m in mols]
                n = len(fps)
                sim = sum(sum(DataStructs.BulkTanimotoSimilarity(fps[i],fps[:i])) for i in range(1,n))
                row.update(novelty=float(d.novel_known.mean()),training_novelty=float(d.novel_train.mean()),
                           scaffold_novelty=float(d.novel_scaffold.mean()),internal_diversity=1-2*sim/(n*(n-1)) if n>1 else None,
                           mean_QED=float(d.QED.mean()),mean_SA=float(d.SA_score.mean()),
                           predicted_dual_hits=int((d.dual_pIC50>=6).sum()),
                           predicted_dual_selective_hits=int(((d.dual_pIC50>=6)&(d.joint_selectivity_fold>=10)).sum()))
                d.to_csv(OUT/f"molecules_T{temp}_seed{seed}.csv",index=False)
            summary.append(row)
            print(json.dumps(row),flush=True)
    pd.DataFrame(summary).to_csv(OUT/"baseline_metrics.csv",index=False)
    pd.DataFrame(summary).groupby("temperature").agg({k:["mean","std"] for k in ["validity","uniqueness","novelty","training_novelty","scaffold_novelty","internal_diversity","mean_QED","mean_SA","predicted_dual_hits","predicted_dual_selective_hits"] if k in pd.DataFrame(summary)}).to_csv(OUT/"temperature_summary.csv")
if __name__ == "__main__":
    main()
