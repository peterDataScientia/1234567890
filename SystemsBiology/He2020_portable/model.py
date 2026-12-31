import ast,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
class Model:
    def __init__(self,variant='original_logistic'):
        self.data=json.loads(Path(__file__).with_name('model.json').read_text())
        self.variant=variant
        self.config=self.data['variants'][variant]
    def simulate(self,days=7,palbociclib=0,estrogen=.01,fulvestrant=0,deprivation=False):
        if not np.isfinite([days,palbociclib,estrogen,fulvestrant]).all() or min(days,palbociclib,estrogen,fulvestrant)<0 or days==0: raise ValueError('positive duration and nonnegative doses required')
        d=self.data;p=np.array(d['parameters']);c=self.config
        allowed=(ast.Expression,ast.BinOp,ast.UnaryOp,ast.Name,ast.Load,ast.Constant,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow,ast.USub,ast.UAdd)
        codes=[]
        for e in d['expressions']:
            tree=ast.parse(' '.join(e.split()),mode='eval')
            if not all(isinstance(n,allowed) for n in ast.walk(tree)):raise ValueError('invalid expression')
            codes.append(compile(tree,'<arithmetic>','eval'))
        def rhs(t,x,e2,ici,palbo,treatment):
            env=dict(zip(d['parameter_names'],p));env.update(zip(d['states'],x));env.update(E2=e2,ICI=ici,palbo=palbo)
            f=np.array([eval(k,{'__builtins__':{}},env) for k in codes])
            if treatment:
                n=x[13];z=max(x[12],0);rate=p[52]/1000*(1+p[53]*z**p[55]/(p[54]**p[55]+z**p[55]))
                f[13]=c['scale']*rate*n*(np.log(c['K']/max(n,1e-15))/np.log(c['K']) if c['growth']=='gompertz' else 1-n/c['K'])
                if c['resistance']:
                    r=max(x[14],0);f[3]+=.819*r**4.87/(.06**4.87+r**4.87);f=np.r_[f,1e-4*palbo-1e-3*x[14]]
            return f
        def run(y,a,b,e,i,pb,treat,grid):
            sol=solve_ivp(lambda t,x:rhs(t,x,e,i,pb,treat),(a,b),y,method='BDF',rtol=1e-8,atol=1e-9,t_eval=grid)
            if not sol.success or not np.isfinite(sol.y).all():raise RuntimeError(sol.message)
            return sol.y
        y=np.ones(14);y[[2,5]]=0
        y=run(y,0,1000,.01,0,0,False,[1000])[:,-1];y[[2,5]]=0;y[13]=1
        if c['resistance']:y=np.r_[y,0]
        end=days*24;edges=[0,72,end] if deprivation and end>72 else [0,end];xs=[];ts=[]
        for j,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
            grid=np.unique(np.r_[a,np.arange(a,b,1),b])
            x=run(y,a,b,p[57+j] if deprivation else estrogen,fulvestrant,palbociclib,True,grid);y=x[:,-1];xs.append(x[:,int(j>0):]);ts.append(grid[int(j>0):])
        x=np.column_stack(xs)
        obs=np.vstack([x[6],x[3]+x[4]+x[5],x[0]+x[1]+x[2],x[7]+x[4]+x[9],x[12],x[10]+x[11]+x[12],x[13]])
        result=dict(zip(['cMyc','cyclinD1_total','ER_total','p21_total','ppRb','Rb_total','cell'],obs/obs[:,0,None]))
        return dict(time_h=np.concatenate(ts),states=x,**result)
def load_model(variant='original_logistic'):return Model(variant)

def banner(color=True):
    """Display package identity, affiliation and scientific attribution."""
    import textwrap
    from importlib.metadata import version, PackageNotFoundError
    try:
        v = version("he2020-portable")
    except PackageNotFoundError:
        v = "0.1.2"
    width = 78
    rows = []
    def line(s="", tone="", center=False):
        s = s.center(width) if center else "  " + s.ljust(width-2)
        rows.append(("║", s, "║", tone))
    def rule(left="╠", right="╣"):
        rows.append((left, "═"*width, right, ""))
    def section(s):
        rule()
        line(s, "\033[1;34m", True)
        rule()
    def paragraph(s):
        for part in textwrap.wrap(s, width-4):
            line(part)
        line()
    rule("╔","╗")
    line("He2020 PORTABLE", "\033[1;34m", True)
    line("Version " + v, "", True)
    line("COMPUTATIONAL SYSTEMS BIOLOGY FRAMEWORK", "\033[1;34m", True)
    section("DEVELOPER INFORMATION")
    for s in [
        "Developer   : Anthony Peter",
        "Maintainer  : Anthony Peter",
        "Department  : Department of Chemistry",
        "College     : Mkwawa University College of Education (MUCE)",
        "University  : University of Dar es Salaam (UDSM)",
        "Location    : Iringa, Tanzania",
        "Email       : anthony.pete@udsm.ac.tz",
    ]:
        line(s, "\033[36m")
    section("PACKAGE SUMMARY")
    paragraph("He2020 Portable is a computational systems biology framework designed for mechanistic modeling and simulation of breast cancer cell proliferation, estrogen receptor signaling, cell cycle regulation, and pharmacological responses to endocrine therapy and CDK4/6 inhibition.")
    paragraph("The framework integrates ordinary differential equation (ODE) modeling, numerical simulation, alternative cell growth formulations, and exploratory drug resistance modeling.")
    paragraph("It provides a portable and reproducible computational environment for investigating treatment response, dose-dependent effects, and cellular signaling dynamics, supporting research in systems pharmacology, computational oncology, and mathematical biology.")
    section("RESEARCH APPLICATIONS")
    for s in ["Computational Systems Biology","Systems Pharmacology","Computational Oncology","Mathematical Biology","Pharmacodynamic Modeling","Drug Resistance Modeling"]:
        line("• " + s)
    section("TECHNICAL INFORMATION")
    for s in ["Programming Language : Python","Dependencies         : NumPy, SciPy","Numerical Solver     : Backward Differentiation Formula (BDF)","Original Parameters  : 59","Original ODE States  : 14","Model Variants       : 4","Supported Formats    : Python, JSON, MATLAB, SBML"]:
        line(s)
    section("ACKNOWLEDGEMENTS AND SCIENTIFIC ATTRIBUTION")
    paragraph("The developer gratefully acknowledges He et al. (2020) for their foundational mathematical model and publicly available research materials, which provided the scientific basis for the development of He2020 Portable.")
    paragraph("This package adapts and extends the original framework through portable Python implementation, numerical simulation, alternative growth formulations, and exploratory drug resistance modeling.")
    line("Publication DOI            : 10.1098/rsif.2020.0339")
    line("Original Materials License : CC BY 4.0")
    section("RESEARCH DISCLAIMER")
    paragraph("This software is intended for scientific research and educational purposes. Computational predictions do not constitute clinical evidence or recommendations for patient treatment.")
    line("NOT CLINICALLY VALIDATED", "\033[1;33m", True)
    rule("╚","╝")
    import sys
    try:
        from IPython import get_ipython
        from IPython.display import HTML, display
        notebook = type(get_ipython()).__name__ == "ZMQInteractiveShell"
    except ImportError:
        notebook = False
    if notebook:
        from html import escape
        styles = {"\033[1;34m": "color:#2563eb;font-weight:bold", "\033[36m": "color:#0891b2", "\033[1;33m": "color:#b45309;font-weight:bold"}
        rendered = []
        for left, value, right, tone in rows:
            middle = escape(value)
            if color and tone in styles:
                middle = '<span style="' + styles[tone] + '">' + middle + "</span>"
            rendered.append(escape(left) + middle + escape(right))
        display(HTML('<pre style="font-family:monospace;white-space:pre;overflow-x:auto;line-height:1.35">' + "\n".join(rendered) + "</pre>"))
    else:
        use_color = color and getattr(sys.stdout, "isatty", lambda: False)()
        for left, value, right, tone in rows:
            print(left + (tone + value + "\033[0m" if use_color and tone else value) + right)


def show(color=True):
    """Display the complete package information banner."""
    return banner(color=color)


def load_ipython_extension(ipython):
    """Register the He2020 Jupyter line magic."""
    def he2020_magic(line):
        args = line.strip().split()
        if args in ([], ["show"], ["banner"]):
            return banner()
        if args == ["show", "--no-color"]:
            return banner(color=False)
        raise ValueError("Usage: %he2020 show [--no-color]")
    ipython.register_magic_function(he2020_magic, magic_kind="line", magic_name="he2020")


def unload_ipython_extension(ipython):
    ipython.magics_manager.magics["line"].pop("he2020", None)
