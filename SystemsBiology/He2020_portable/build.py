"""Build standalone portable model from archived, attributed He2020 sources."""
from pathlib import Path
import re,json,shutil,zipfile,hashlib
import numpy as np
from scipy.io import savemat
from openpyxl import load_workbook
root=Path(__file__).resolve().parents[1]
src=root/'datasets/He2020'
out=Path(__file__).resolve().parent/'dist'
if out.exists(): shutil.rmtree(out)
pkg=out/'he2020';pkg.mkdir(parents=True,exist_ok=True)
ode=(src/'12800870/rsif20200339_si_003.m').read_text()
main=(src/'12800858/rsif20200339_si_002.m').read_text()
p=np.array([float(i.strip()) for i in re.search(r'PAR\s*=\s*\[([\s\S]*?)\];',main)[1].replace('...','').split(';')])
states=re.findall(r'^(\w+) = x\(\d+\);',ode,re.M)
names=re.findall(r'^(\w+)\s*=\s*PAR\(\d+\)',ode,re.M)+['E2dep1','E2dep2']
assert len(p)==len(names)==59 and len(states)==14
clean='\n'.join(l.split('%')[0] for l in ode.splitlines()).replace('...','')
expr=dict(re.findall(r'^\s*(d\w+)\s*=\s*([^;]+);',clean,re.M))
variants={'original_logistic':{'K':float(p[56]),'scale':1,'growth':'logistic','resistance':False},'recalibrated_logistic':{'K':45.514105075652,'scale':.969219574622229,'growth':'logistic','resistance':False},'gompertz':{'K':5492.80271653059,'scale':1.00071952871892,'growth':'gompertz','resistance':False},'logistic_resistance':{'K':float(p[56]),'scale':1,'growth':'logistic','resistance':True}}
data=dict(parameters=p.tolist(),parameter_names=names,states=states,expressions=[expr['d'+n].replace('^','**') for n in states],variants=variants,source='He et al. 2020 DOI 10.1098/rsif.2020.0339',units={'time':'hour','drug':'uM'})
(pkg/'model.json').write_text(json.dumps(data,indent=2))
savemat(out/'parameters.mat',{'PAR':p[:,None],'parameter_names':np.array(names,dtype=object),'state_names':np.array(states,dtype=object)})
np.savetxt(out/'parameters.csv',np.column_stack([names,p]),fmt='%s',delimiter=',',header='name,value',comments='')
for a,b in [('12800870/rsif20200339_si_003.m','E2ICIpalbo_model.m'),('12800855/rsif20200339_si_004.m','E2ICIpalbo_assignval.m'),('12800867/rsif20200339_si_005.xml','original.sbml.xml'),('12800873/rsif20200339_si_007.xlsx','original_ensemble.xlsx')]:shutil.copyfile(src/a,out/b)
shutil.copyfile(Path(__file__).with_name('model.py'),pkg/'__init__.py')
shutil.copyfile(Path(__file__).with_name('README.md'),out/'README.md')
for name in ('LICENSE','NOTICE.md'):
    shutil.copyfile(Path(__file__).with_name(name),out/name)
(out/'pyproject.toml').write_text('[build-system]\nrequires=["setuptools>=77"]\nbuild-backend="setuptools.build_meta"\n[project]\nname="he2020-portable"\nversion="0.1.2"\ndescription="He2020 Portable is a computational systems biology framework for mechanistic modeling of breast cancer cell proliferation, estrogen receptor signaling, cell cycle regulation, endocrine therapy, CDK4/6 inhibition, alternative growth formulations and exploratory drug resistance. Developed by Anthony Peter, Department of Chemistry, Mkwawa University College of Education (MUCE), University of Dar es Salaam, Iringa, Tanzania. Scientific attribution: He et al. (2020), DOI 10.1098/rsif.2020.0339. Research use only; not clinically validated."\nauthors=[{name="Anthony Peter"},{email="anthony.pete@udsm.ac.tz"}]\ndependencies=["numpy","scipy"]\nreadme="README.md"\nmaintainers=[{name="Anthony Peter",email="anthony.pete@udsm.ac.tz"}]\nlicense={text="MIT (original Python contributions); CC BY 4.0 (adapted materials)"}\n[project.urls]\nHomepage="https://github.com/peterDataScientia/1234567890/tree/main/SystemsBiology/He2020_portable"\n[tool.setuptools]\npackages=["he2020"]\nlicense-files=["LICENSE","NOTICE.md"]\n[tool.setuptools.package-data]\nhe2020=["model.json"]\n')
import sys
sys.path.insert(0,str(out))
from he2020 import load_model
m=load_model()
for name,expected in [('E2',23.406054),('palbo',3.626271)]:
 r=m.simulate(days=7,palbociclib=1 if name=='palbo' else 0)
 assert abs(r['cell'][-1]-expected)<.002,(name,r['cell'][-1])
for v in variants:
 r=load_model(v).simulate(days=7,palbociclib=1)
 assert np.isfinite(r['cell']).all()
(out/'sha256.json').write_text(json.dumps({str(f.relative_to(out)):hashlib.sha256(f.read_bytes()).hexdigest() for f in out.rglob('*') if f.is_file() and '__pycache__' not in str(f)},indent=2))
with zipfile.ZipFile(out.parent/'he2020-portable-v0.1.2.zip','w',zipfile.ZIP_DEFLATED) as z:
 for f in out.rglob('*'):
  if f.is_file() and '__pycache__' not in str(f):z.write(f,f.relative_to(out))
print('Python smoke tests PASS')
