"""C10 audit: read-only comparison to the original MSc CDK datasets."""
import csv, hashlib, json, os, pathlib, platform, subprocess, sys
from datetime import datetime, timezone
from collections import defaultdict
import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

PIN = "a11a8b842f813eff9989c5a009e25bb6f810ee42"
REPO = "peterDataScientia/1234567890"
BASE = f"https://raw.githubusercontent.com/{REPO}/{PIN}/"
ANP = "https://phabidb.vm.uni-freiburg.de/static/anpdb/download/ANPDB_molecules.sdf"
TARGETS = {"CDK2": (1653,448), "CDK4": (1074,251), "CDK6": (660,158)}
out = pathlib.Path(sys.argv[1])
tmp = pathlib.Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=False)
tmp.mkdir(parents=True, exist_ok=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def download(url, path):
    proc = subprocess.run(["curl","--fail","--location","--retry","3","--connect-timeout","30","--max-time","300","--silent","--show-error","--write-out","%{url_effective}","--output",str(path),url],check=True,capture_output=True,text=True)
    return {"url":url,"effective_url":proc.stdout,"bytes":path.stat().st_size,"sha256":sha(path)}
def read_csv(path):
    with path.open(encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f))
def dump(name,obj):
    (out/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
def table(name, rows):
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
def key(m): return Chem.MolToSmiles(m,canonical=True,isomericSmiles=True)
def mol(s):
    m=Chem.MolFromSmiles(s)
    if m is None or m.GetNumAtoms()==0: raise ValueError(f"Unparseable CDK SMILES: {s}")
    return m
def scaffold(m): return MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False)
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=False)
gen_chiral=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
manifest={"utc":datetime.now(timezone.utc).isoformat(),"repository":REPO,"pinned_commit":PIN,"workflow_run":os.getenv("GITHUB_RUN_ID"),"workflow_sha":os.getenv("GITHUB_SHA"),"python":platform.python_version(),"rdkit":rdBase.rdkitVersion,"numpy":np.__version__,"sources":{},"license":"ANPDB: CC BY-NC 4.0, https://phabidb.vm.uni-freiburg.de/anpdb/license/","citation":"Betow et al. (2026), Nucleic Acids Research 54(D1), D1336-D1344, doi:10.1093/nar/gkaf1186","method":{"identity":"RDKit canonical isomeric SMILES; no salt stripping, neutralization, tautomer adjustment or stereo removal","scaffold":"Bemis-Murcko non-generic, atom/bond types retained, chirality ignored in scaffold definition; empty acyclic scaffold excluded","fingerprint":"RDKit Morgan radius 2, 2048 bits, primary non-chiral (original model settings); secondary chirality-aware","similarity":"maximum Tanimoto across all reference structures, not a calibrated applicability-domain threshold","deduplication":"canonical isomeric identity; all SDF record indices retained"}}
refs={}; train={}; hold={}; integrity=[]
for t,(ntrain,ntest) in TARGETS.items():
    files={"data":f"files/{t}_provisional_model_ready.csv","holdout":f"CDK_pilot_results/{t}_test_predictions.csv","config":f"CDK_LOCKED_VALIDATION/outputs/{t}/SVR/run_config.json","saved":f"CDK_LOCKED_VALIDATION/outputs/{t}/SVR/holdout_predictions.csv"}
    paths={}
    for label,rel in files.items():
        p=tmp/f"{t}_{label}"
        manifest["sources"][rel]=download(BASE+rel,p); paths[label]=p
    config=json.loads(paths["config"].read_text())
    assert config["data_sha256"]==sha(paths["data"]), f"{t} dataset SHA mismatch"
    historical_holdout_hash_match = config["holdout_sha256"]==sha(paths["holdout"])
    assert (config["n_train"],config["n_test"])==(ntrain,ntest)
    d=read_csv(paths["data"]); h=read_csv(paths["holdout"])
    by={r["SMILES"]:r for r in d}; hs={r["SMILES"] for r in h}
    assert len(by)==len(d)==ntrain+ntest and len(hs)==len(h)==ntest and hs<=by.keys()
    assert all(np.isclose(float(by[r["SMILES"]]["pIC50"]),float(r["observed"])) for r in h)
    saved={r["SMILES"]:r for r in read_csv(paths["saved"])}
    assert set(saved)==hs and all(np.isclose(float(r["observed"]),float(saved[r["SMILES"]]["pIC50"]),rtol=0,atol=1e-8) for r in h), f"{t} locked membership or label mismatch"
    tr=set(by)-hs
    assert not ({by[s]["scaffold"] for s in tr}&{by[s]["scaffold"] for s in hs}), f"{t} locked scaffold split mismatch"
    m={s:mol(s) for s in by}
    refs[t]={key(v):v for v in m.values()}
    train[t]={key(m[s]):m[s] for s in tr}
    hold[t]={key(m[s]):m[s] for s in hs}
    assert not (train[t].keys()&hold[t].keys()), f"{t} canonical identity collision across split"
    integrity.append(dict(target=t,rows=len(d),training_rows=len(tr),holdout_rows=len(h),unique_isomeric=len(refs[t]),data_sha256=sha(paths["data"]),holdout_sha256=sha(paths["holdout"]),dataset_hash_match=True,historical_holdout_hash_match=historical_holdout_hash_match,expected_holdout_sha256=config["holdout_sha256"],locked_membership_and_labels_match=True))
table("locked_input_integrity.csv",integrity)
source=tmp/"ANPDB_molecules.sdf"
manifest["sources"]["ANPDB_official_SDF"]=download(ANP,source)
# License attribution applies to ANPDB-derived outputs; raw SDF is not redistributed.
np_mols={}; ids=defaultdict(list); invalid=[]; records=0
supplier=Chem.SDMolSupplier(str(source),sanitize=True,removeHs=True,strictParsing=True)
for i,m in enumerate(supplier,1):
    records=i
    if m is None or m.GetNumAtoms()==0:
        invalid.append(i); continue
    k=key(m)
    if not k: invalid.append(i); continue
    np_mols.setdefault(k,Chem.MolFromSmiles(k))
    ids[k].append(i)
assert records>=10000 and len(np_mols)>=9000, "Unexpected official ANPDB file size/parse coverage"
assert all(v is not None for v in np_mols.values())
manifest["anpdb"]={"records":records,"invalid_records":len(invalid),"invalid_record_indices":invalid,"valid_records":records-len(invalid),"unique_isomeric_molecules":len(np_mols),"duplicate_valid_records":records-len(invalid)-len(np_mols)}
np_sc={s:scaffold(m) for s,m in np_mols.items()}
np_scset={s for s in np_sc.values() if s}
manifest["anpdb"]["unique_nonempty_scaffolds"]=len(np_scset)
manifest["anpdb"]["acyclic_molecules"]=sum(not s for s in np_sc.values())
queries=sorted(np_mols)
qf=[gen.GetFingerprint(np_mols[s]) for s in queries]
qc=[gen_chiral.GetFingerprint(np_mols[s]) for s in queries]
def merged(parts): return {k:v for part in parts.values() for k,v in part.items()}
refs["CDK_union"]=merged(refs); train["CDK_union"]=merged(train); hold["CDK_union"]=merged(hold)
summary=[]; details=[]
for group,sets in [("full",refs),("training",train),("holdout",hold)]:
    for t,ref in sets.items():
        refkeys=sorted(ref)
        scset={scaffold(m) for m in ref.values()}-{""}
        rf=[gen.GetFingerprint(ref[k]) for k in refkeys]
        rc=[gen_chiral.GetFingerprint(ref[k]) for k in refkeys]
        overlap=set(queries)&ref.keys()
        sco=np_scset&scset
        scores=[]; chir=[]
        for idx,k in enumerate(queries):
            sim=DataStructs.BulkTanimotoSimilarity(qf[idx],rf)
            j=int(np.argmax(sim)); score=float(sim[j])
            ch=float(max(DataStructs.BulkTanimotoSimilarity(qc[idx],rc)))
            scores.append(score); chir.append(ch)
            details.append(dict(reference=t,subset=group,anpdb_record_indices=";".join(map(str,ids[k])),anpdb_canonical_isomeric_smiles=k,exact_match=k in overlap,scaffold_status="acyclic" if not np_sc[k] else ("shared" if np_sc[k] in scset else "not_shared"),max_tanimoto=score,nearest_cdk_smiles=refkeys[j],max_tanimoto_chiral=ch))
        ar=np.array(scores)
        summary.append(dict(reference=t,subset=group,reference_unique_molecules=len(ref),anpdb_unique_molecules=len(queries),exact_shared=len(overlap),exact_pct_anpdb=100*len(overlap)/len(queries),exact_pct_reference=100*len(overlap)/len(ref),reference_unique_nonempty_scaffolds=len(scset),anpdb_unique_nonempty_scaffolds=len(np_scset),shared_nonempty_scaffolds=len(sco),shared_scaffold_pct_anpdb=100*len(sco)/len(np_scset),shared_scaffold_pct_reference=100*len(sco)/len(scset),anpdb_molecules_with_shared_scaffold=sum(bool(s) and s in scset for s in np_sc.values()),anpdb_acyclic_molecules=manifest["anpdb"]["acyclic_molecules"],median_max_tanimoto=float(np.median(ar)),q1=float(np.quantile(ar,.25)),q3=float(np.quantile(ar,.75)),mean_max_tanimoto=float(ar.mean()),max_tanimoto=float(ar.max()),n_ge_030=int((ar>=.3).sum()),n_ge_040=int((ar>=.4).sum()),n_ge_050=int((ar>=.5).sum()),n_ge_060=int((ar>=.6).sum()),n_ge_070=int((ar>=.7).sum()),median_max_tanimoto_chiral=float(np.median(chir))))
table("summary.csv",summary)
# Detailed table is compressed deterministically; no raw SDF or models are committed.
import gzip
with (out/"per_molecule.csv.gz").open("wb") as raw:
    with gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as gz:
        import io
        with io.TextIOWrapper(gz,encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(details[0]))
            w.writeheader(); w.writerows(details)
manifest["output_sha256"]={p.name:sha(p) for p in out.iterdir() if p.is_file()}
dump("provenance.json",manifest)
report=["# C10 — ANPDB chemical-space audit","",f"Original MSc commit: `{PIN}`.",f"ANPDB valid unique isomeric molecules: {len(queries):,} from {records:,} SDF records; nonempty Murcko scaffolds: {len(np_scset):,}.","", "Reference | Unique molecules | Exact shared | Shared scaffolds | Median maximum Tanimoto | N ≥ 0.5","---|---:|---:|---:|---:|---:"]
for row in summary:
    if row["subset"]=="full": report.append(f'{row["reference"]} | {row["reference_unique_molecules"]} | {row["exact_shared"]} | {row["shared_nonempty_scaffolds"]} | {row["median_max_tanimoto"]:.4f} | {row["n_ge_050"]}')
report+=["","Dataset SHA-256 checks and locked holdout membership and label checks passed. Historical holdout hash discrepancies are recorded in locked_input_integrity.csv. No model training or data changes.","","Overlap measures chemical coverage of the pinned datasets, not geographic sampling bias, kinase inhibition or clinical efficacy. Full-set comparisons are descriptive; training-only comparisons are provided separately.","","ANPDB source: University of Freiburg, CC BY-NC 4.0. Betow et al. (2026), doi:10.1093/nar/gkaf1186. Derived data: canonicalization, scaffold extraction and similarity calculations; raw SDF not redistributed."]
(out/"README.md").write_text("\n".join(report)+"\n")
print("\n".join(report),flush=True)
