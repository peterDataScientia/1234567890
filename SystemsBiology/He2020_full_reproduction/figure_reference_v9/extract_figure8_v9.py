"""Digitize vector paths from user-supplied He2020 PDF, page 10.
No use of simulation outputs. Drawing IDs and tick IDs are pinned to the supplied edition.
Exclude continuous resistance points outside visible axis (clipped near day 38).
"""
import hashlib,sys,csv
import fitz
import numpy as np
from pathlib import Path
pdf=Path(sys.argv[1]); out=Path(sys.argv[2])
assert hashlib.sha256(pdf.read_bytes()).hexdigest()=="58449bf088732ec682e04f96ce764bab3d0ee80b5b03d2b3a5a6d2a6fba8ee4e"
D=fitz.open(pdf)[9].get_drawings()
assert len(D)==9361
def center(i):
 r=D[i]['rect'];return (r.x0+r.x1)/2,(r.y0+r.y1)/2
# Plot calibrations: grid indices at x=0,60; y=low,high and tick values.
panels=[
 ('cell',0,6,7,39,0,200,75,76),
 ('cyclinD1_total',79,85,86,126,1,2,164,165),
 ('ppRb',166,172,173,205,.4,1.2,241,242),
]
alternate=[
 ('cell',243,249,250,282,0,200,304,1744,'alternate_E2dep_palbo'),
 ('cyclinD1_total',1757,1763,1764,1812,.8,2,1852,3209,'alternate_E2dep_palbo'),
 ('ppRb',3210,3216,3217,3281,.4,1.2,3325,4764,'alternate_E2dep_palbo'),
 ('cell',4765,4771,4772,4804,0,200,4836,6280,'alternate_ICI_palbo'),
 ('cyclinD1_total',6283,6289,6290,6338,.8,2,6378,7675,'alternate_ICI_palbo'),
 ('ppRb',7676,7682,7683,7747,.4,1.2,7791,9231,'alternate_ICI_palbo'),
]
def segments(d):
 for item in d['items']:
  if item[0]=='l': yield np.array(item[1]),np.array(item[2])
  elif item[0]=='c':
   p=np.array([tuple(q) for q in item[1:]])
   t=np.linspace(0,1,33)[:,None];q=(1-t)**3*p[0]+3*(1-t)**2*t*p[1]+3*(1-t)*t*t*p[2]+t**3*p[3]
   yield from zip(q[:-1],q[1:])
  elif item[0]=='re':
   r=item[1];q=np.array([[r.x0,r.y0],[r.x1,r.y0],[r.x1,r.y1],[r.x0,r.y1],[r.x0,r.y0]])
   yield from zip(q[:-1],q[1:])
  else: raise ValueError(item[0])
def intersections(seg,x):
 ys=[]
 for a,b in seg:
  if min(a[0],b[0])<=x<=max(a[0],b[0]) and abs(b[0]-a[0])>1e-10:
   ys.append(a[1]+(x-a[0])*(b[1]-a[1])/(b[0]-a[0]))
 return ys
rows=[]
def add(obs,xa,xb,ya,yb,lo,hi,reg,paths,method):
 x0,x1=center(xa)[0],center(xb)[0];y0,y1=center(ya)[1],center(yb)[1]
 fac=(hi-lo)/(y0-y1)
 if method=='filled_path_intersection':
  seg=list(segments(D[paths[0]]))
  for day in range(1,60):
   x=x0+(x1-x0)*day/60;ys=intersections(seg,x)
   if len(ys)<2:continue
   y=(min(ys)+max(ys))/2; val=lo+(y0-y)*fac
   if obs=='cell' and val>199:continue
   rows.append([reg,obs,day,val,(max(ys)-min(ys))*fac/2,method])
 else:
  polys=[]
  for i in paths:
   d=D[i]
   seg=list(segments(d))
   if len(seg)>0 and not np.allclose(seg[-1][1],seg[0][0]): seg.append((seg[-1][1],seg[0][0]))
   polys.append((d['rect'],seg))
  for day in range(1,60):
   x=x0+(x1-x0)*day/60
   ys=[y for rect,seg in polys if rect.x0<=x<=rect.x1 for y in intersections(seg,x)]
   if len(ys)<2:continue
   y=(min(ys)+max(ys))/2
   rows.append([reg,obs,day,lo+(y0-y)*fac,(max(ys)-min(ys))*fac/2,method])

for obs,xa,xb,ya,yb,lo,hi,n,r in panels:
 for reg,i in [('continuous_no_resistance',n),('continuous_resistance',r)]:
  add(obs,xa,xb,ya,yb,lo,hi,reg,[i],'filled_path_intersection')
for obs,xa,xb,ya,yb,lo,hi,a,b,reg in alternate:
 add(obs,xa,xb,ya,yb,lo,hi,reg,range(a,b),'hourly_vector_segment_center')
assert len(rows)>650
with out.open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['regimen','observable','day','reference','half_stroke_resolution','extraction']);w.writerows(rows)
print('rows',len(rows))
for row in rows:
 if row[1]=='cell' and row[2] in (10,30,35,38,59):print(row)
