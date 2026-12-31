import csv,json
from pathlib import Path
out=Path(__file__).parent
base=out.parent
def read(p):
 with p.open() as f:return list(csv.DictReader(f))
def save(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
data=read(base/'experimental_audit_v1/cellular_ic50.csv')
rows=[]
for line in ['MCF7','T47D']:
 subset=[r for r in data if r['cell_line']==line]
 parent=float(next(r['IC50'] for r in subset if r['condition']=='parent_DMSO'))
 for r in subset:
  if r['condition']=='parent_DMSO':continue
  value=float(r['IC50'])
  rows.append(dict(cell_line=line,condition=r['condition'],parent_IC50_nM=parent,condition_IC50_nM=value,parent_over_condition=parent/value,source=r['source']))
save('external_contrasts.csv',rows)
ci=read(base/'experimental_audit_v1/combination_index.csv')
pairs=[r for r in ci if r['dinaciclib_nM'] and r['palbociclib_nM'] and not r['endocrine_drug_nM']]
save('combination_context.csv',pairs)
env=read(base/'propagation_v4/envelopes.csv')
contrasts=[]
for s in sorted(set(float(r['inhibition']) for r in env)):
 a={r['scenario']:r for r in env if float(r['inhibition'])==s}
 c=float(a['CDK2']['min_cell'])
 contrasts.append(dict(inhibition=s,dual_incremental_reduction_min=1-float(a['CDK24']['max_cell'])/c,dual_incremental_reduction_max=1-float(a['CDK24']['min_cell'])/c))
save('model_increment.csv',contrasts)
(out/'status.json').write_text(json.dumps(dict(external_contrasts=len(rows),combination_pairs=len(pairs),model_contrasts=len(contrasts),fitted=False,quantitative_validation=False,reason='No matched selective CDK2 vs CDK2/4 response curves or intracellular target engagement. Resistant contexts absent from ODE. CI for nonselective dinaciclib plus palbociclib cannot validate CDK6-sparing synergy.',source_doi=['10.1158/2159-8290.CD-23-0954','10.1038/s41698-022-00311-6']),indent=2))
