import sys,os
from fractions import Fraction as F
from pathlib import Path
post='30'
r=F('.186'+post);q=r/(1-r)
V=F('.075');ss=F('.789')
def gain(k):return min(q+V,q/(1-V/(ss*k)))
def assemble(u,vals):
 p,rho,k,Q,k2,Q2,f,g,K,B,W,diff,k22,fac,C,sh,C2,mu,ratio=vals
 C2*=F('.24')
 b=F(round(B*10**9),10**9)
 f=W+(1-2*b)*diff;g=W-2*b*diff
 k=min(k,F('.39'));k2=min(k,k2)
 return [u,f,g,k,p,rho,mu,0,gain(k),K,C,V,b,ratio,sh,C2,k2,gain(k2)]
def read(n):return [list(map(F,t.split())) for t in Path(n).read_text().splitlines()]
data=read('predecessor.txt')
front=read('low/low'+post)+read('mid/rows'+post)
for i in range(50,101):
 a=data[i]
 a[8],a[17]=gain(a[3]),gain(a[16])
for x in sys.argv[1:]:
 fn,ids=x.split(':');ids=list(map(int,ids.split(',')))
 for line in open('fit/'+fn):
  if line.startswith('row '):
   i=int(line.split()[1])
   if i not in ids:continue
   data[i+17]=assemble(data[i+17][0],list(map(F,line.split()[3:])))
rows=front+data[50:63]+read('high/range30')+read('detail/records')+data[91:]
lastA=0;lastp=1
for i,a in enumerate(rows,1):
 _,f,g,k,p,*_=a;b=a[12]
 A=f*b+g*(F('.5')-b)-F('.5')
 raw=max(0,A);p=p+(F('.5')-F('.2617'))*max(0,-A)
 if raw<lastA or p>lastp:print("MONO",i,float(p),float(lastp),float(raw),float(lastA),file=sys.stderr)
 print(*a)
 lastA=raw;lastp=p
