"""A local diagnostic for the signed integral. Pass the checker arguments.
Only the scalar at two fixed points is compared here. It uses the row
parameters unchanged and does not replace the full certificate checks.
"""
import sys
from pathlib import Path
from fractions import Fraction as F
from dataclasses import replace
import independent_sec as v

r,gamma,small,medium,large,sigma,xi1,xi2,guard,H,D,y0,y1,e1=map(F,sys.argv[2:])
q,S,d=r/(1-r),1/(4*gamma)-F(1,2),r*(1+gamma)
table=[v.Line(*map(F,line.split())) for line in Path(sys.argv[1]).read_text().splitlines()
       if line.strip() and not line.lstrip().startswith("#")]
y=F(93,80)
i,row=next((j,b) for j,b in enumerate(table,1) if b.u==y)
assert row.v==large and row.raw<0 and row.omega==0
label=v.History(r,large,sigma)
f,g,h,j=row.f,row.g,row.b,row.c
first=v.head_function(f,f,h,r-row.fee-v.EPS,row,label)
second=v.head_function(g,row.A,j,r+row.nu/(g*j),replace(row,k=row.k2,Q=row.Q2,
                       ratio=row.ratio2,share=row.share2),label,v.fs.params(i))
liability=v.charge(label,S,row.raw,True)
a,k=v.support_affine(label,v.ET)
vertices=v.suffix_pieces(label)
s=label.bounds(F(0))[1]/(1-row.k2-label.eta)

for u,w in ((F(309,250),F(309,250)),(F(29,20),F(69,50))):
    modes=[mode for (lo,hi),mode in v.fs.regions2(i,q,1/q) if lo<=w<=hi]
    assert modes==[F(7,10)]
    x=2*(h*u+j*w)
    slower=g*j*w+S*y
    K=f*h*u+slower
    o1,o2=K/f,slower/g-h*u
    deficit=max(0,row.share*row.K-slower)
    z=S*y-x/2
    base=(first(o1,u,modes[0])+second(o2,w)-h*f*u*(d+r*u)-j*g*w*(d+r*w)
          -S*y*(d+r*y)+y*liability+row.p*(y-x)+(w-u)*(row.rho+row.nu*(y-w))
          +u*(row.fee*max(0,K+deficit-row.K)+row.extra*deficit)
          +(1-D/H)*v.triangle(q,x,z)+D/H*v.triangle(q,x,z+H)
          +(v.XC-q)*(v.RT/v.T)**2*max(0,x-v.T))
    original=g*min(j*w,j*w-(o2+v.NEGW)/2)
    revised=g*v.suffix_area(o2-2*j*w,2*j*w,s)/2
    assert original>=0
    losses=[v.CO*S*y-b for b in v.first_choices(row,label,u,w,o1,o2)]
    old=base+min(max(v.TOP*t,a*t/k,-a*original) for t in losses)
    new=base+min(max(l*t-p*revised for l,p in vertices) for t in losses)
    extra=base+min(max(l*t-p*original for l,p in vertices) for t in losses)
    ramp=base+min(max(v.TOP*t,a*t/k,-a*revised) for t in losses)
    assert new<0<old
    if u==F(29,20):assert min(extra,ramp)>0
    print(u,w,y,"former, additional lines alone, integral alone, both (floor in billionths)",
          *(x*10**9//1 for x in (old,extra,ramp,new)))
