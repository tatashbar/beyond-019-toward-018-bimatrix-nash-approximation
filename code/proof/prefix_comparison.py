"""Freeze band 60. Compare all older prefix choices with the exact integral.
Use the secondary verifier's arithmetic, checking both closed predictor cells.
"""
from fractions import Fraction as F
from dataclasses import replace
from pathlib import Path
from sys import argv
import independent_sec as v

r,gamma,small,medium,large,sigma,xi1,xi2,guard,H,D,y0,y1,e1=map(F,argv[2:])
q,S,d=r/(1-r),1/(4*gamma)-F(1,2),r*(1+gamma)
table=[v.Line(*map(F,s.split())) for s in Path(argv[1]).read_text().splitlines()]
i=60
row=table[i-1]
x1,x2,y=F(17195144,15159231),F(1),F(889,1000)
low=table[i-2].u
assert row.u==y and row.v==large and row.raw==row.omega==0 and q<x1<1/q
label=v.History(r,large,sigma)
f,g,h,j=row.f,row.g,row.b,row.c
first=v.head_function(f,f,h,r-row.fee-v.EPS,row,label)
second=v.head_function(g,row.A,j,r+row.nu/(g*j),replace(row,k=row.k2,Q=row.Q2,
                  ratio=row.ratio2,share=row.share2),label,v.fs.params(i))
x=2*(h*x1+j*x2)
slower=g*j*x2+S*y
K=f*h*x1+slower
o1,o2=K/f,slower/g-h*x1
s=label.bounds(F(0))[1]/(1-row.k2-label.eta)
mass=g*v.suffix_area(o2-2*j*x2,2*j*x2,s)/2
def price(dk,dm):
    gap=max(0,row.K*row.share-dm-slower)
    return x1*(row.fee*max(0,K+gap-row.K+dk)+row.extra*gap)
z=S*y-x/2
core=(second(o2,x2)-h*f*x1*(d+r*x1)-j*g*x2*(d+r*x2)-S*y*(d+r*y)
      +y*v.charge(label,S,row.raw,True)+row.p*(y-x)+(x2-x1)*(row.rho+row.nu*(y-x2))
      +min(price(0,0),price(F('.188'),F('.09')))
      +(1-D/H)*v.triangle(q,x,z)+D/H*v.triangle(q,x,z+H)
      +(v.XC-q)*(v.RT/v.T)**2*max(0,x-v.T))
options=[]
for credit in v.first_choices(row,label,x1,x2,o1,o2):
    loss=v.CO*S*y-credit
    options.append(max(l*loss-mass*bonus for l,bonus in v.suffix_pieces(label)))
assert len(options)==11 and mass>=0
count=0
for (a,b),mode in v.ranges(q,1/q,low,y,row,S,0,r,False,r-row.fee-v.EPS,M=4,alpha=F('.35')):
    if a<=x2<=b:
        base=core+first(o1,x1,mode)
        old,new=base+min(options[:5]),base+min(options)
        print(i,a,b,'prefix estimates before/after in billionths (floor)',old*10**9//1,new*10**9//1,
              'best length',('.04','.065','.09','.12','.15','.175')[options.index(min(options))-5])
        assert new<0
        if old>0: count+=1
assert count

