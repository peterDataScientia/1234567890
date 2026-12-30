"""Approximate digitization of He2020 published figures; not deposited numerical data.
Source main DOI 10.1098/rsif.2020.0339, supplement rsif20200339_si_001.
Coordinates correspond to 1250px high page render; crop sampling avoids grid lines.
"""
import fitz, numpy as np, pandas as pd, sys
from PIL import Image
from pathlib import Path
main,supp,out=map(Path,sys.argv[1:4])
def page(path,i,scale):
    doc=fitz.open(path);p=doc[i-1].get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False)
    im=Image.frombytes('RGB',(p.width,p.height),p.samples);im.thumbnail((1000,1250))
    return np.asarray(im,dtype=float)
a=page(main,9,1.8); b=page(supp,17,2); c=page(main,10,2); d=page(supp,18,2); e=page(supp,23,2)
rows=[]
def add(fig,obs,cond,idx,val,err,series=''):
    rows.append(dict(figure=fig,observable=obs,condition=cond,index=idx,reference=val,approx_resolution=err,series=series))
dep='E2dep';ici='E2ICI500nM';pal='E2palbo1uM';di='E2depICI500nM';dp='E2deppalbo1uM'
def heat(img,fig,obs,conds,x0,x1,y0,y1,bx,barzero,barstep,step):
    # Colorbar mapping calibrated by two labeled ticks.
    yp=np.arange(int(y0+2),int(y1-1))
    palet=np.median(img[yp,bx-1:bx+2,:],axis=1)
    vals=(barzero-yp)*step/barstep
    for j,cond in enumerate(conds):
        for k in range(44):
            x=x0+(j+.5)*(x1-x0)/len(conds);y=y0+(k+.5)*(y1-y0)/44
            # Grid over central pixels; sample inside upper-left quadrant of each cell.
            ix=int(x-(x1-x0)/len(conds)*.23);iy=int(y-(y1-y0)/44*.25)
            patch=img[iy:iy+2,ix-1:ix+2].reshape(-1,3)
            rgb=patch[np.argmax(patch.sum(axis=1))]
            ind=np.argmin(((palet-rgb)**2).sum(axis=1))
            add(fig,obs,cond,k+1,max(0,float(vals[ind])),max(step/12,step/barstep*2,step*.6 if fig=='7' else 0),'abs_sensitivity')
heat(a,'7','cMyc',[dep,ici,pal,di,dp],167,287,75,410,302,409,38.6,2)
heat(a,'7','Rb_total',[dep,ici,di],410,520,75,410,534,409,34.2,1)
heat(a,'7','cell',['E2',dep,ici,pal,di,dp],647,760,75,410,773,409,33,2)
heat(b,'S2','cyclinD1_total',[dep,ici,di],287,428,157,587,445,586,51,0.1)
heat(b,'S2','ER_total',[dep,ici,di],593,734,157,587,752,586,42,0.1)
heat(b,'S2','p21_total',[dep,ici,di],287,428,657,1086,445,1085,90.7,0.5)
heat(b,'S2','ppRb',[dep,ici,pal,di,dp],580,735,657,1086,752,1085,101,1)
# Fig8 digitization uses known axes; colored line detection only. Black alternative
# in panel c is omitted when ambiguous with axes/grid; visual manually sampled below.
def curve(panel,obs,cond,rect,yr,col,days):
    x0,x1,y0,y1=rect
    for day in days:
        x=round(x0+day/60*(x1-x0));p=c[y0+2:y1-1,x-1:x+2];r,g,b=p[:,:,0],p[:,:,1],p[:,:,2]
        mask={'magenta':(r>145)&(b>145)&(g<125),'cyan':(g>150)&(b>150)&(r<135),'blue':(b>140)&(r<125)&(g<150)}[col]
        ys=np.where(mask)[0]
        if len(ys):
            ref=yr[1]-((np.min(ys)+1 if col=='magenta' and panel in ('b','c') and day>=30 else np.median(ys)+2))/(y1-y0)*(yr[1]-yr[0])
            add('8',obs,cond,day,float(ref),3*(yr[1]-yr[0])/(y1-y0),panel)
for panel,yy in [('a',(109,253)),('b',(352,500)),('c',(599,749))]:
    y0,y1=yy
    for obs,xx,yr in [('cell',(126,315),(0,200)),('cyclinD1_total',(362,552),(.9,2) if panel=='a' else (.8,2)),('ppRb',(600,790),(.35,1.2))]:
        rect=(*xx,y0,y1)
        curve(panel,obs,'continuous_resistance',rect,yr,'magenta',[10,20,30,40,50,59] if obs!='cell' else [10,20,30,35])
        if panel=='a':curve(panel,obs,'continuous_no_resistance',rect,yr,'cyan',[10,20,30,40,50,59])
        if panel=='b':curve(panel,obs,'alternate_E2dep_palbo',rect,yr,'blue',[10,20,30,40,50,59])
# Panel c black line and panel b/c mixed treatment colors: manual points
# on the full alternating trajectory, not separate colored segments.
for panel,case,curves in [
    ('b','alternate_E2dep_palbo',{'cell':[3,5,9,12,26,40],'cyclinD1_total':[1,.88,1.02,.94,1.1,.98],'ppRb':[.40,.53,.51,.42,.60,.67]}),
    ('c','alternate_ICI_palbo',{'cell':[3,5,8,11,25,40],'cyclinD1_total':[1,.87,1.02,.94,1.1,.98],'ppRb':[.41,.52,.53,.44,.60,.67]})]:
    existing={(r['series'],r['condition'],r['observable'],r['index']) for r in rows if r['figure']=='8'}
    for obs,vs in curves.items():
        for day,v in zip([10,20,30,40,50,59],vs):
            if (panel,case,obs,day) not in existing:add('8',obs,case,day,v,5 if obs=='cell' else .06,panel)
# S3 CV trace (percent); x-axis spans 0 to 45.
for k in range(1,45):
    x=round(179+k*(457-179)/45);p=d[392:604,x-1:x+2];r,g,bl=p[:,:,0],p[:,:,1],p[:,:,2]
    ys=np.where((r>150)&(g<120)&(bl<120))[0]
    if len(ys):add('S3','CV_percent','variable_parameters',k,float((603-(392+np.median(ys)))*70/(603-391)),1.5,'CV')
# S3 histogram support read from displayed plot (not an exact cohort count).
add('S3','cost_support','published',0,167,3,'minimum_approx')
add('S3','cost_support','published',0,300,3,'maximum_approx')
# S9 center-line values read at published plotted timepoints; ~2 percentage point uncertainty.
for case,values in [('dep_ici',[[0,3,3,3],[-14,-10,-7,-6],[8,20,14,13],[3,8,1,0]]),('dep_palbo',[[10,20,11,9],[3,7,2,0],[6,14,9,8],[0,3,-2,-3]])]:
    for name,vals in zip(['exp_HSA','exp_Bliss','sim_HSA','sim_Bliss'],values):
        for day,val in zip([1,3,6,7],vals):add('S9',name,case,day,val,2,'manual_centerline')
pd.DataFrame(rows).to_csv(out,index=False)
print(pd.DataFrame(rows).groupby('figure').size())
