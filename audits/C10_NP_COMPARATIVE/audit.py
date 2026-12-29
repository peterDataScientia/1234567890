"""Read-only comparative natural-product chemical-space audit."""
import csv, hashlib, io, json, os, platform, re, subprocess, zipfile
from array import array
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urljoin
import numpy as np
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
# Full COCONUT metadata may exceed Python CSV default field size.
csv.field_size_limit(2**31-1)
PIN = "a11a8b842f813eff9989c5a009e25bb6f810ee42"
TARGETS = ("CDK2", "CDK4", "CDK6")
HASHES = dict(zip(TARGETS, ["771fdc4ad5d44862aaa04116fc71b9c4b6495cc402926b7ef83683ca59464995","31d53a3afd796dac71d72f92498bc162e0dc0a7be960b8b4f5ba6b8dbbf647b2","6bcc496cd44334b862ffcb7be917b9e05858140bcd34b284cf53b930a74f2bc9"]))
OUT = Path(os.environ["AUDIT_OUT"])
OUT.mkdir(parents=True, exist_ok=True)
TMP = Path(os.environ["RUNNER_TEMP"]) / "np-comparative"
TMP.mkdir(exist_ok=True)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
gen_chiral = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
sources, stats, overlaps, similarity = {}, {}, [], []
def digest(path, algorithm="sha256"):
    with open(path,"rb") as f: return hashlib.file_digest(f,algorithm).hexdigest()
def download(name,url,sha=None):
    path=TMP/name
    print("Downloading",url,flush=True)
    effective=subprocess.check_output(["curl","--fail","--location","--retry","2","--connect-timeout","30","--max-time","1800","--silent","--show-error","-o",str(path),"-w","%{url_effective}",url],text=True)
    got=digest(path)
    if sha and got != sha: raise RuntimeError(f"{name}: SHA256 mismatch {got}")
    sources[name]={"url":url,"effective_url":effective,"sha256":got,"bytes":path.stat().st_size}
    return path
def identity(m): return Chem.MolToSmiles(m,canonical=True,isomericSmiles=True)
def connectivity(m):
    m=Chem.Mol(m); Chem.RemoveStereochemistry(m)
    return identity(m)
def scaffold(m): return MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False)
def parse(sm): return Chem.MolFromSmiles(sm) if sm else None
class Library:
    def __init__(self,name):
        self.name=name; self.keys=set(); self.conn=set(); self.scaf=set(); self.fps=[]; self.fp_chiral=[]; self.order=[]; self.acyclic=0; self.records=0; self.invalid=0
    def add(self,m):
        self.records+=1
        if m is None or m.GetNumAtoms()==0: self.invalid+=1; return
        k=identity(m)
        if k in self.keys: return
        self.keys.add(k); self.order.append(k)
        self.conn.add(connectivity(m)); s=scaffold(m)
        if s: self.scaf.add(s)
        else: self.acyclic+=1
        self.fps.append(gen.GetFingerprint(m))
        if self.name=="ANPDB": self.fp_chiral.append(gen_chiral.GetFingerprint(m))
    def finish(self):
        stats[self.name]={"records":self.records,"invalid":self.invalid,"unique_molecules":len(self.keys),"unique_connectivity":len(self.conn),"unique_nonempty_scaffolds":len(self.scaf),"acyclic_molecules":self.acyclic,"duplicates":self.records-self.invalid-len(self.keys)}
        print(self.name,stats[self.name],flush=True)
def read_table(path):
    with open(path,encoding="utf-8-sig",newline="") as f: return list(csv.DictReader(f))
def from_rows(name,rows):
    lib=Library(name)
    for row in rows: lib.add(parse(row["SMILES"]))
    lib.finish(); return lib
def union(name,libs):
    lib=Library(name)
    for key in sorted(set.union(*(x.keys for x in libs))): lib.add(parse(key))
    lib.finish(); return lib
def overlap(a,b):
    row={"library":a.name,"reference":b.name}
    for kind in ("keys","conn","scaf"):
        x,y=getattr(a,kind),getattr(b,kind); n=len(x&y)
        row.update({kind+"_query":len(x),kind+"_reference":len(y),kind+"_shared":n,kind+"_pct_query":100*n/len(x) if x else None,kind+"_pct_reference":100*n/len(y) if y else None})
    overlaps.append(row); print("OVERLAP",row,flush=True)
def summarize(a,b,values,mode="ECFP4"):
    x=np.asarray(values,dtype=np.float64)
    assert len(x)==len(a.keys) and len(x)>0
    q=np.quantile(x,[0,.05,.25,.5,.75,.95,1])
    row={"library":a.name,"reference":b.name,"fingerprint":mode,"n":len(x),"mean":float(x.mean()),**dict(zip(("min","p05","p25","median","p75","p95","max"),map(float,q)))}
    for t in (.3,.4,.5,.6,.7,.8,.9,1.):
        row[f"n_ge_{t:g}"]=int(np.count_nonzero(x>=t))
    similarity.append(row); print("SIMILARITY",row,flush=True)
def maxsim(fp, refs): return max(DataStructs.BulkTanimotoSimilarity(fp,refs)) if refs else 0.
def read_coconut(path,lib):
    with zipfile.ZipFile(path) as z:
        members=[n for n in z.namelist() if n.lower().endswith(".csv") and not n.startswith("__MACOSX")]
        if len(members)!=1: raise ValueError(members)
        with z.open(members[0]) as f:
            reader=csv.DictReader(io.TextIOWrapper(f,encoding="utf-8-sig",newline=""))
            fields={x.lower().strip():x for x in reader.fieldnames}
            # Use explicit isomeric canonical SMILES when supplied.
            key=next((fields[x] for x in ("isomeric_smiles","canonical_smiles","smiles") if x in fields),None)
            if not key: raise ValueError(reader.fieldnames)
            sources[path.name]["smiles_column"]=key
            for i,row in enumerate(reader):
                lib.add(parse(row[key]))
                if (i+1)%100000==0: print("COCONUT parsed",i+1,flush=True)
def read_lotus(path,lib):
    with open(path,encoding="utf-8-sig") as f:
        for i,line in enumerate(f):
            fields=line.split()
            if not fields: continue
            if i==0 and fields[0].lower() in ("smiles","canonical_smiles","isomeric_smiles"): continue
            lib.add(parse(fields[0]))
            if (i+1)%100000==0: print("LOTUS parsed",i+1,flush=True)
def lotus_download():
    page="https://lotus.naturalproducts.net/download"
    try:
        html=subprocess.check_output(["curl","-fLsS","--max-time","60",page],text=True)
        candidates=re.findall(r'href\s*=\s*["\']([^"\']+)["\']',html,re.I)
        candidates=[urljoin(page,x) for x in candidates if re.search(r'\.smi(?:[?#]|$)',x,re.I)]
        for url in candidates:
            try: return download("LOTUS_DB.smi",url)
            except subprocess.CalledProcessError: pass
    except subprocess.CalledProcessError: pass
    # Explicit research-deposit fallback, never substitute the unseen screening subset.
    path=download("LOTUS_DB.smi","https://zenodo.org/records/19733706/files/LOTUS_DB.smi?download=1")
    if digest(path,"md5")!="0cf9461cc4db45e82909bf9b1e2a285d": raise RuntimeError("LOTUS archive MD5 mismatch")
    sources[path.name]["release_note"]="Research deposit DOI 10.5281/zenodo.19733706; official landing-page link unavailable. Not asserted identical to original screening snapshot."
    return path

base=f"https://raw.githubusercontent.com/peterDataScientia/1234567890/{PIN}/"
full,train,hold=[],[],[]
for t,expected in zip(TARGETS,(2101,1325,818)):
    data=read_table(download(t+"_data.csv",base+f"files/{t}_provisional_model_ready.csv",HASHES[t]))
    h=read_table(download(t+"_holdout.csv",base+f"CDK_LOCKED_VALIDATION/outputs/{t}/SVR/holdout_predictions.csv"))
    old=read_table(download(t+"_pilot_holdout.csv",base+f"CDK_pilot_results/{t}_test_predictions.csv"))
    assert len(data)==expected
    hv={r["SMILES"]:float(r["pIC50"]) for r in h}
    ov={r["SMILES"]:float(r["observed"]) for r in old}
    dv={r["SMILES"]:float(r["pIC50"]) for r in data}
    assert hv.keys()==ov.keys() and hv.keys()<=dv.keys()
    assert all(abs(hv[k]-dv[k])<1e-8 and abs(hv[k]-ov[k])<1e-8 for k in hv)
    full.append(from_rows(t,data))
    train.append(from_rows(t+"_train",[r for r in data if r["SMILES"] not in hv]))
    hold.append(from_rows(t+"_holdout",h))
    assert not train[-1].keys & hold[-1].keys and train[-1].keys | hold[-1].keys == full[-1].keys
allcdk=union("CDK_union",full); alltrain=union("CDK_train_union",train)
assert len(allcdk.keys)==3166
ap=download("ANPDB.sdf","https://phabidb.vm.uni-freiburg.de/static/anpdb/download/ANPDB_molecules.sdf","7a68085202e1a163f13b3948d395d51afe7405c186d33d51c034e61fbe880485")
an=Library("ANPDB")
for m in Chem.SDMolSupplier(str(ap)): an.add(m)
an.finish(); assert len(an.keys)==11444 and len(an.scaf)==3740
def cdk_metrics(lib):
    refs=full+[allcdk]+train+[alltrain]
    for r in refs: overlap(lib,r)
    results={r.name:array("d") for r in refs}
    for i,fp in enumerate(lib.fps):
        tr=[maxsim(fp,r.fps) for r in train]; ho=[maxsim(fp,r.fps) for r in hold]
        fu=[max(a,b) for a,b in zip(tr,ho)]
        for r,v in zip(refs,fu+[max(fu)]+tr+[max(tr)]): results[r.name].append(v)
        if (i+1)%50000==0: print(lib.name,"CDK similarities",i+1,flush=True)
    for r in refs: summarize(lib,r,results[r.name])
    return results
an_cdk=cdk_metrics(an)
assert len(an.keys & allcdk.keys)==9 and len(an.scaf & allcdk.scaf)==11

# Exact nearest-neighbor calculation. Popcount bounds can only exclude candidates
# whose maximum mathematically possible Tanimoto cannot exceed the current score.
def anpdb_against(lib):
    groups=defaultdict(list)
    for fp in lib.fps: groups[fp.GetNumOnBits()].append(fp)
    out=array("d")
    for i,(key,fp) in enumerate(zip(an.order,an.fps)):
        if key in lib.keys: best=1.
        else:
            a=fp.GetNumOnBits(); best=0.
            bounds=sorted(((min(a,b)/max(a,b) if max(a,b) else 1.,b) for b in groups),reverse=True)
            for bound,b in bounds:
                if bound<=best: break
                best=max(best,maxsim(fp,groups[b]))
                if best==1: break
        out.append(best)
        if (i+1)%1000==0: print("ANPDB vs",lib.name,i+1,flush=True)
    summarize(an,lib,out)
    return out

np_libs=[]; an_np={}
for name in ("COCONUT","LOTUS"):
    lib=Library(name)
    if name=="COCONUT":
        # Prefer original November export if still hosted; otherwise explicit latest dated release.
        try:
            path=download("coconut_csv-11-2026.zip","https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_csv-11-2026.zip")
        except subprocess.CalledProcessError:
            path=download("coconut_csv-12-2026.zip","https://coconut.s3.uni-jena.de/prod/downloads/2026-12/coconut_csv-12-2026.zip")
        read_coconut(path,lib)
    else: read_lotus(lotus_download(),lib)
    lib.finish(); assert len(lib.keys)>100000 and lib.invalid/max(lib.records,1)<.05
    cdk_metrics(lib)
    overlap(an,lib); overlap(lib,an)
    an_np[name]=anpdb_against(lib)
    lib.fps.clear(); lib.order.clear()
    np_libs.append(lib)
coco,lotus=np_libs
overlap(coco,lotus); overlap(lotus,coco)
combined=Library("COCONUT_LOTUS_union")
for k in ("keys","conn","scaf"): setattr(combined,k,getattr(coco,k)|getattr(lotus,k))
overlap(an,combined); overlap(combined,an)
summarize(an,combined,np.maximum(an_np["COCONUT"],an_np["LOTUS"]))
incremental={kind:{"ANPDB_total":len(getattr(an,kind)),"absent_from_both":len(getattr(an,kind)-getattr(combined,kind)),"present_in_either":len(getattr(an,kind)&getattr(combined,kind)),"absent_from_both_and_CDK":len(getattr(an,kind)-getattr(combined,kind)-getattr(allcdk,kind))} for kind in ("keys","conn","scaf")}
def write_rows(name,rows):
    with (OUT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
write_rows("overlap.csv",overlaps)
write_rows("similarity_summary.csv",similarity)
# Do not redistribute raw NP structures; retain per-record hashed identifiers and scores.
rows=[]
for i,k in enumerate(an.order):
    m=parse(k); s=scaffold(m)
    rows.append({"ANPDB_identity_sha256":hashlib.sha256(k.encode()).hexdigest(),"in_COCONUT":k in coco.keys,"in_LOTUS":k in lotus.keys,"connectivity_in_either":connectivity(m) in combined.conn,"scaffold_in_either":bool(s and s in combined.scaf),"max_COCONUT":an_np["COCONUT"][i],"max_LOTUS":an_np["LOTUS"][i],**{f"max_{n}":v[i] for n,v in an_cdk.items()}})
write_rows("ANPDB_per_molecule.csv",rows)
(OUT/"incremental_ANPDB.json").write_text(json.dumps(incremental,indent=2))
(OUT/"library_counts.json").write_text(json.dumps(stats,indent=2))
provenance={"utc":datetime.now(timezone.utc).isoformat(),"pinned_commit":PIN,"workflow_run":os.environ["GITHUB_RUN_ID"],"workflow_sha":os.environ["GITHUB_SHA"],"python":platform.python_version(),"rdkit":rdBase.rdkitVersion,"numpy":np.__version__,"sources":sources,"method":{"molecular_identity":"canonical isomeric SMILES, no extra salt stripping, neutralization or tautomer adjustment; stereochemistry preserved","connectivity":"remove stereochemistry only before canonical SMILES; isotopes retained","scaffold":"non-generic Bemis-Murcko, chirality ignored; empty acyclic scaffolds excluded","fingerprint":"Morgan radius 2, 2048 bits, non-chiral as original model; similarity does not establish identity or applicability domain","holdouts":"locked and pilot membership and pIC50 agree; training excludes locked holdout; descriptive only","references":"full pinned CDK datasets, training-only subsets and union; full NP releases, not unseen-screening subsets","source_note":"COCONUT and LOTUS snapshot may differ from original screening if original export unavailable"},"citations":{"ANPDB":"10.1093/nar/gkaf1186 (CC BY-NC 4.0)","COCONUT":"10.1093/nar/gkae1063","LOTUS":"10.7554/eLife.70780"},"output_sha256":{p.name:digest(p) for p in OUT.iterdir() if p.is_file()}}
(OUT/"provenance.json").write_text(json.dumps(provenance,indent=2))
print("AUDIT COMPLETE",json.dumps(incremental),flush=True)
