"""Build a generator corpus excluding the union of historical QSAR holdouts.
Run: python prepare_dataset.py
Original CSVs are never modified.
"""
from pathlib import Path
import json
import hashlib
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.model_selection import GroupShuffleSplit

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = DATA / "prepared"
TARGETS = ("CDK2", "CDK4", "CDK6")
SEED = 2026

def canonical(s):
    mol = Chem.MolFromSmiles(str(s))
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError(f"Invalid SMILES: {s}")
    return Chem.MolToSmiles(mol, isomericSmiles=True)

def identity(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False)

def scaffold(s):
    return MurckoScaffold.MurckoScaffoldSmiles(smiles=s, includeChirality=False)

def main():
    frames, holdouts, hashes, counts = [], [], {}, {}
    for target in TARGETS:
        for suffix in ("provisional_model_ready", "test_predictions"):
            path = DATA / f"{target}_{suffix}.csv"
            hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
            df = pd.read_csv(path)
            if df.empty or df["SMILES"].isna().any():
                raise ValueError(f"Empty dataset or missing SMILES: {path}")
            df["SMILES"] = df["SMILES"].map(canonical)
            df["identity"] = df["SMILES"].map(identity)
            df["target"] = target
            counts[path.name] = len(df)
            if suffix == "test_predictions":
                holdouts.append(df)
            else:
                frames.append(df)
    full = pd.concat(frames, ignore_index=True)
    held = pd.concat(holdouts, ignore_index=True)
    for target in TARGETS:
        if not set(held.loc[held.target == target, "SMILES"]) <= set(full.loc[full.target == target, "SMILES"]):
            raise ValueError(f"Holdout not contained in source cohort: {target}")
    forbidden = set(held.identity)
    held_scaffolds = {scaffold(s) for s in held.SMILES} - {""}
    corpus = full.groupby("SMILES", as_index=False).agg(
        identity=("identity", "first"),
        targets=("target", lambda x: ";".join(sorted(set(x)))))
    corpus["scaffold"] = corpus.SMILES.map(scaffold)
    excluded = corpus[corpus.identity.isin(forbidden) | corpus.scaffold.isin(held_scaffolds)].copy()
    eligible = corpus.drop(index=excluded.index).sort_values("SMILES").reset_index(drop=True)
    # Acyclic compounds share a conservative single group.
    groups = eligible.scaffold.replace("", "__ACYCLIC__")
    train_idx, val_idx = next(GroupShuffleSplit(n_splits=1, test_size=0.1, random_state=SEED).split(eligible, groups=groups))
    train, val = eligible.iloc[train_idx], eligible.iloc[val_idx]
    assert not set(train.identity) & set(val.identity)
    assert not set(train.scaffold) & set(val.scaffold)
    assert not set(eligible.identity) & forbidden
    assert not set(eligible.scaffold) & held_scaffolds
    assert len(train) + len(val) + len(excluded) == len(corpus)
    OUT.mkdir(parents=True, exist_ok=True)
    for name, frame in (("generator_train", train), ("generator_validation", val), ("excluded_holdout_related", excluded), ("all_known_compounds", corpus)):
        frame.to_csv(OUT / f"{name}.csv", index=False)
    report = dict(seed=SEED, rdkit=rdBase.rdkitVersion, input_sha256=hashes,
                  input_rows=counts, unique_known=len(corpus), excluded=len(excluded),
                  eligible=len(eligible), train=len(train), validation=len(val),
                  validation_fraction=len(val)/len(eligible), status="PASS")
    (OUT / "dataset_audit.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))

if __name__ == "__main__":
    main()
