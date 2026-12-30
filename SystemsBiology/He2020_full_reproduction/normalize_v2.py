"""Raw workbook normalization audit, He et al. 2020; CC BY 4.0.
Compares documented baseline/control normalization and loading-control alternatives.
No candidate formula is silently chosen as author truth."""
import csv,json,hashlib,math
from pathlib import Path
import numpy as np
import openpyxl
root=Path("SystemsBiology")
raw=root/"datasets/He2020/12800861/rsif20200339_si_006.xlsx"
ref=root/"He2020_matlab/results"
out=root/"He2020_full_reproduction/results/figure_audit_v2/normalization";out.mkdir(parents=True,exist_ok=True)
w=openpyxl.load_workbook(raw,data_only=True)
def readcsv(p):
    with p.open() as f:return list(csv.DictReader(f))
def write(name,rows):
    with (out/name).open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
pc=readcsv(ref/"protein_comparison.csv");cc=readcsv(ref/"cell_comparison.csv")
prows=[];crows=[];replicates=[];checks=[];loading=[]
def ar(sh,r,c,n):return np.array([sh.cell(r,j).value for j in range(c,c+n)],float)
for case,r,c in [('E2dep',14,2),('E2ICI500nM',3,10),('E2depICI500nM',14,10),('E2palbo1uM',24,7),('E2deppalbo1uM',24,11)]:
    proteins=['cMyc','cyclinD1_total','ER_total','p21_total','ppRb','Rb_total'] if r!=24 else ['cMyc','ppRb']
    for i,protein in enumerate(proteins):
        author=[a for a in pc if a["condition"]==case and a["protein"]==protein]
        for norm in ['none','actin','tubulin','mean_actin_tubulin','geometric_loading']:
            if r==24 and norm=='geometric_loading':continue
            if r==24 and norm in ('tubulin','mean_actin_tubulin'):continue
            vectors=[]
            for j,sh in enumerate(w.worksheets[:3],1):
                if r!=24:
                    tr=ar(sh,r+2+i,c,6);ct=ar(sh,5+i,2,6)
                    if norm!='none':
                        a,b=ar(sh,r,c,6),ar(sh,3,2,6);u,v=ar(sh,r+1,c,6),ar(sh,4,2,6)
                        if norm=='tubulin':a,b=u,v
                        if norm=='mean_actin_tubulin':a,b=(a+u)/2,(b+v)/2
                        if norm=='geometric_loading':a,b=np.sqrt(a*u),np.sqrt(b*v)
                        tr=tr/a;ct=ct/b
                else:
                    tr=np.r_[ar(sh,25+i,2,1),ar(sh,25+i,c,4)];ct=ar(sh,25+i,2,5)
                    if norm=='actin':tr=tr/np.r_[ar(sh,24,2,1),ar(sh,24,c,4)];ct=ct/ar(sh,24,2,5)
                assert np.all(np.isfinite(tr)) and np.all(np.isfinite(ct)) and np.all(tr>0) and np.all(ct>0)
                ctl=ct/ct[0]; uncapped=(tr/tr[0])/ctl
                day3=3 if r!=24 else 2
                ctl[day3+1:]=ctl[day3]
                vec=(tr/tr[0])/ctl;vectors.append(vec)
                if i==0 and norm=='none':
                    ts=[0,4,24,72,144,168] if r!=24 else [0,24,72,144,168]
                    ac=ar(sh,r,c,6) if r!=24 else np.r_[ar(sh,24,2,1),ar(sh,24,c,4)]
                    bc=ar(sh,3,2,6) if r!=24 else ar(sh,24,2,5)
                    tu=ar(sh,r+1,c,6) if r!=24 else np.full(5,np.nan)
                    tv=ar(sh,4,2,6) if r!=24 else np.full(5,np.nan)
                    for t,aa,bb,uu,vv in zip(ts,ac,bc,tu,tv):
                        loading.append(dict(condition=case,replicate=j,time_h=t,treat_actin=aa,control_actin=bb,treat_tubulin=uu,control_tubulin=vv))
                for t,val in zip([0,4,24,72,144,168] if r!=24 else [0,24,72,144,168],uncapped):
                    replicates.append(dict(condition=case,protein=protein,normalization=norm+'_uncapped',replicate=j,workbook_time_h=t,normalized=float(val)))
                for t,val in zip([0,4,24,72,144,168] if r!=24 else [0,24,72,144,168],vec):
                    replicates.append(dict(condition=case,protein=protein,normalization=norm,replicate=j,workbook_time_h=t,normalized=float(val)))
            a=np.array(vectors);assert len(vectors)==3 and a.shape[1]==len(author);mu=a.mean(0);sd=a.std(0,ddof=1)
            for idx,(v,s,refrow) in enumerate(zip(mu,sd,author)):
                t=([0,4,24,72,144,168] if r!=24 else [0,24,72,144,168])[idx]
                prows.append(dict(condition=case,protein=protein,normalization=norm,workbook_time_h=t,script_time_h=int(refrow["time_h"]),mean=float(v),sd=float(s),sem=float(s/math.sqrt(3)),author_mean=float(refrow["observed_mean"]),author_sem=float(refrow["observed_sem"]),mean_difference=float(v)-float(refrow["observed_mean"])))
# Recompute paired day-zero ratios from every raw Coulter technical reading.
cases=[("E2dep",3,10,2,9),("E2ICI500nM",3,10,5,10),("E2depICI500nM",3,16,2,11),("E2",62,69,2,68),("E2palbo1uM",62,69,5,69),("E2deppalbo1uM",62,75,2,70)]
for case,z,first,col,summaryrow in cases:
    allvals=[];within=[]
    for j,sh in enumerate(w.worksheets[3:],1):
        denom=np.array([sh.cell(z+k,2).value for k in range(3)],float)
        vv=[np.ones(3)]
        for offset in [0,13,26,39]:
            vv.append(np.array([sh.cell(first+offset+k,col).value for k in range(3)],float)/denom)
        a=np.array(vv);means=a.mean(axis=1);within.append(means);allvals.append(a)
        stored=np.array([sh.cell(summaryrow,k).value for k in range(14,19)],float)
        checks.append({"condition":case,"biological_replicate":j,"max_abs_difference_from_cached_workbook_means":float(np.max(np.abs(means-stored)))})
        for t,rv in zip([0,24,72,144,168],a):
            for k,v in enumerate(rv,1):replicates.append(dict(condition=case,protein="cell",normalization="paired_day0",replicate=f"{j}.{k}",workbook_time_h=t,normalized=float(v)))
    a=np.array(within);mu=a.mean(0);sd=a.std(0,ddof=1)
    author=[a for a in cc if a["condition"]==case]
    for idx,(v,s,refrow) in enumerate(zip(mu,sd,author)):
        crows.append(dict(condition=case,time_h=int(refrow["time_h"]),mean=float(v),sd=float(s),sem=float(s/math.sqrt(3)),author_mean=float(refrow["observed_mean"]),author_sem=float(refrow["observed_sem"]),mean_difference=float(v)-float(refrow["observed_mean"])))
write("protein_normalization_candidates.csv",prows);write("cell_normalization.csv",crows);write("normalized_replicates.csv",replicates);write("cell_workbook_formula_check.csv",checks);write("loading_controls_raw.csv",loading)
scores={}
for norm in sorted(set(a["normalization"] for a in prows)):
    rr=[a for a in prows if a["normalization"]==norm and a["workbook_time_h"]>0];scores[norm]={"n":len(rr),"rmse_vs_author_script_mean":float(np.sqrt(np.mean([a["mean_difference"]**2 for a in rr])))}
summary={"raw_workbook_sha256":hashlib.sha256(raw.read_bytes()).hexdigest(),"sheets":w.sheetnames,"protein_candidates":scores,"cell_points":len(crows),"cell_nonbaseline_rmse_vs_author_means":float(np.sqrt(np.mean([a["mean_difference"]**2 for a in crows if a["time_h"]>0]))),"cell_within_sheet_max_difference_vs_cached_values":max(a["max_abs_difference_from_cached_workbook_means"] for a in checks),"time_label_discrepancies":sum(a["workbook_time_h"]!=a["script_time_h"] for a in prows if a["normalization"]=="none"),"cell_points_matching_author_within_0.001":sum(abs(a["mean_difference"])<=.001 for a in crows),"notes":["Raw workbook cell count normalization uses paired within-replicate counts and averages three biological replicates; script means do not necessarily match","Protein candidates test own baseline then control normalization with day-3 cap (supplement lines 192-208); loading-control alternatives are not asserted to be exact","Workbook day 6 vs script day 5 for 18 protein series","Subsequent attempted refit uses published script means and SD=SEM*sqrt(3), not the unreconciled raw data"]}
(out/"normalization_summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary,indent=2))
