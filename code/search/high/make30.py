import sys,os
from fractions import Fraction as F
from pathlib import Path
r=F(os.getenv("R",".18630"));q=r/(1-r)
V=F('.075');ss=F('.789')
def gain(k):return min(q+V,q/(1-V/(ss*k)))
def assemble(u,vals):
 p,rho,k,Q,k2,Q2,f,g,K,B,W,diff,k22,fac,C,sh,C2,mu,ratio=vals
 C2*=F('.24')
 b=F(round(B*10**9),10**9)
 f=W+(1-2*b)*diff;g=W-2*b*diff
 k=min(k,F('.39'));k2=min(k,k2)
 return [u,f,g,k,p,rho,mu,0,gain(k),K,C,V,b,ratio,sh,C2,k2,gain(k2)]
data=[list(map(F,l.split()[:18])) for l in Path('points').read_text().splitlines()]
p={}


for path in ['lplog','front30','front31','back31','left67','right67']:
 for line in open(path):
  if not line.startswith('row '):continue
  i=int(line.split()[1]);left=path=='left67'
  u=(data[i-1][0]+data[i-2][0])/2 if left else data[i-1][0]
  p[i,left]=assemble(u,list(map(F,line.split()[3:])))
lastP=1;lastA=0
for i in range(46,68):
 for left in ([True,False] if i==67 else [False]):
  row=p[i,left]
  u,f,g,k,price,*_=row;b=row[12];A=f*b+g*(F('.5')-b)-F('.5')
  if i==46:row[3]-=F('.00011')
  elif i==47:row[3]-=F('.00008')
  row[16]=min(row[3],row[16])
  row[8]=gain(row[3]);row[17]=gain(row[16])
  print(i, int(left),float(u),float(price),float(A),file=sys.stderr)
  if A<lastA or price>lastP:raise ValueError('MONO!')
  print(*row)
  lastA=A;lastP=price

