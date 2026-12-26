import csv,json,pathlib
p=pathlib.Path("stereochemistry_audit")
base=list(csv.DictReader((p/"results/audit_v0.0.1.csv").open()))
notes={r["name"]:r for r in csv.DictReader((p/"references/review_v0.0.2.csv").open())}
for r in base:
    n=notes.get(r["name"],{})
    r["review_source"]=n.get("source","")
    r["review_finding"]=n.get("finding","")
    r["review_claim"]=n.get("status","")
    r["final_status"]="VISUAL_REVIEW_REQUIRED" if r["status"]=="DATABASE_MATCH" else "UNRESOLVED"
    # Manual notes are hypotheses until the cited source is independently checked.
    r["figure_verified"]="NO"
with (p/"results/audit_v0.0.2.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(base[0]));w.writeheader();w.writerows(base)
(p/"results/summary_v0.0.2.json").write_text(json.dumps({"count":len(base),"statuses":{s:sum(r["final_status"]==s for r in base) for s in sorted(set(r["final_status"] for r in base))},"figure_verified":False},indent=2))
