from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
b=Path("SystemsBiology/He2020_full_reproduction")
o=b/"results/parameter_audit_v8"
ref=pd.read_csv(b/"figure_reference_v2/reference_v2.csv",dtype={"figure":str})
mapping=pd.read_csv(o/"parameter_mapping.csv")
ids=mapping.loc[mapping.variable.astype(str).str.lower().isin(["1","true"]),"index"].tolist()
assert len(ids)==44
parts=[]
for name in ("nominal","set271"):
    s=pd.read_csv(o/f"sensitivity_{name}.csv")
    s["index"]=s.parameter.map({v:i+1 for i,v in enumerate(ids)})
    h=ref[ref.figure.isin(["7","S2"])].merge(s,on=["observable","condition","index"],validate="many_to_one")
    h["reproduction"]=h.sensitivity.abs()
    h["method"]=name
    parts.append(h)
r=pd.read_csv(o/"resistance_trajectories.csv")
for name,g in r.groupby("vector"):
    l=g.melt(id_vars=["regimen","day"],value_vars=["cell","cyclinD1_total","ppRb"],var_name="observable",value_name="reproduction")
    h=ref[ref.figure=="8"].merge(l,left_on=["condition","index","observable"],right_on=["regimen","day","observable"],validate="many_to_one")
    h["method"]=name
    parts.append(h)
d=pd.concat(parts,ignore_index=True)
d["error"]=d.reproduction-d.reference
d.to_csv(o/"pointwise.csv",index=False)
# Duplicate digitized panels are not independent points; aggregate reference at same time/condition.
u=d.groupby(["figure","method","observable","condition","index"],as_index=False).agg(reference=("reference","median"),reproduction=("reproduction","first"))
u["error"]=u.reproduction-u.reference
m=u.groupby(["figure","method","observable"]).error.agg(n="size",rmse=lambda x:np.sqrt(np.mean(x*x)),mae=lambda x:np.mean(abs(x))).reset_index()
m.to_csv(o/"metrics_unique.csv",index=False)
d[d.figure=="8"].groupby(["observable","condition"]).agg(reference_rows=("reference","size"),first_day=("index","min"),last_day=("index","max")).to_csv(o/"figure8_reference_coverage.csv")
f,ax=plt.subplots(2,2,figsize=(10,7),sharex=True)
for (reg,g),a in zip(r.groupby("regimen"),ax.flat):
    for name,z in g.groupby("vector"): a.plot(z.day,z.cell,label=name)
    rr=ref[(ref.figure=="8")&(ref.observable=="cell")&(ref.condition==reg)]
    a.scatter(rr["index"],rr.reference,c="black",s=14,label="digitized reference")
    a.set(title=reg,xlabel="Day",ylabel="Normalized cells")
    a.legend(fontsize=7)
f.tight_layout();f.savefig(o/"figure8_full_simulated_trajectories.png",dpi=160);plt.close(f)
print(m.to_string(index=False))
(o/"REPORT.md").write_text("""# He2020 v8: source identity and carrying-capacity audit

The MATLAB/script and SBML nominal parameters agree after the explicit /1000 conversion of k_pro (index 53). The 59 vector entries plus three treatment inputs account for the 62 model parameters; the SBML also stores six initial observable totals. The deposited ensemble contains 400 entries, 316 exactly distinct vectors, and 44 varying rows. The nominal vector's closest member by RMS log-ratio is set 271 (not proof of author's plotted identity). Set 36 and 76 are minima under the earlier day-5/day-6 training conventions. All direct costs use the same 84 calibration rows only. No optimization or selection by prediction data.

Equation 39 is preserved: K is index 57. The source nominal K=37.3859 and deposited cohort range 22.9865–54.3055; normalized cell count starts at one. Accordingly curves from the unchanged model cannot exceed their own K. Do not alter K or multiply outputs to force Figure 8 alignment. Eq40–41 and endocrine-first seven-day alternation are unchanged from v7. The published reference has incomplete late continuous-resistance coverage, so the full plotted reproduction trajectory is not a full digitized curve comparison. Unique comparison metrics collapse repeated panels by median reference. The original source does not establish how long-term growth beyond its K was produced. Full quantitative reproduction and original genetic-algorithm recovery remain unresolved.
""")
