import csv,json,itertools
from pathlib import Path
out=Path(__file__).parent
with (out.parent/'resistance_v6/scenarios.csv').open() as f: data=list(csv.DictReader(f))
groups={}
for r in data:
 key=tuple(float(r[k]) for k in ['cyclinE_synthesis_multiplier','CDK2_flux_multiplier','w4','inhibition'])
 groups.setdefault(key,{})[r['strategy']]=r
rows=[]
for key,g in sorted(groups.items()):
 assert len(g)==6
 a={k:float(v['relative_cell']) for k,v in g.items()}
 for k,v in g.items():
  assert abs(a[k]-float(v['treated_cell'])/float(v['untreated_cell']))<1e-10
 rows.append(dict(zip(['cyclinE_multiplier','CDK2_flux_multiplier','w4','inhibition'],key))|dict(cdk2=a['CDK2'],dual=a['CDK24'],triple=a['CDK246'],cdk46=a['CDK46'],increment=1-a['CDK24']/a['CDK2'],dual_triple_gap=a['CDK24']-a['CDK246']))
def save(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Descriptive criteria, not clinical thresholds or significance tests.
def passes(r,b,g,c,d):
 return r['increment']>=b and abs(r['dual_triple_gap'])<=g and r['cdk46']>=c and r['dual']<=d
for r in rows:r['primary_pass']=passes(r,.10,.05,.5,.2)
save('windows.csv',rows)
sensitivity=[]
for b,g,c,d in itertools.product([.05,.1,.2],[.02,.05,.1],[.3,.5,.7],[.1,.2,.3]):
 selected=[r for r in rows if passes(r,b,g,c,d)]
 sensitivity.append(dict(min_increment=b,max_absolute_dual_triple_gap=g,min_cdk46_relative_cell=c,max_dual_relative_cell=d,n_pass=len(selected),n_total=len(rows)))
save('threshold_sensitivity.csv',sensitivity)
selected=[r for r in rows if r['primary_pass']]
(out/'status.json').write_text(json.dumps(dict(n=len(rows),primary_pass=len(selected),threshold_sets=len(sensitivity),primary_criteria=dict(min_increment=.1,max_absolute_dual_triple_gap=.05,min_cdk46_relative_cell=.5,max_dual_relative_cell=.2),selected=selected,validated=False,interpretation='Post hoc exploratory scenario screening, not clinical therapeutic window or statistical significance. Recomputed directly from named relative_cell column; v6 contrasts used ppRb column for CDK46 and incremental/gap calculations, so those earlier contrasts were mislabeled.'),indent=2))
