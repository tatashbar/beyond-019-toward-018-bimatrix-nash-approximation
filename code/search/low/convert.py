from fractions import Fraction as F
import sys
def As(x):
 x=F(x)
 return F(round(x*10**9),10**9)
def row(line):
 num,*n=map(As,line.split())
 r,gamma,lo,hi,chi,fee,bate,V,ref,M,N,mult,f,g,k,p0,rho,cov,K,C,B,eps,sl,k2,eps2,sl2,mx,pv=n
 assert cov>=0
 q=r/(1-r)
 Q=min(q+V,q/(1-V/(k*ref)));Q2=min(q+V,q/(1-V/(k2*ref)))
 delta=F('.5')-B*f-(F('.5')-B)*g
 assert delta>=0
 p=p0-F('.2383')*delta
 return ' '.join(map(str,[hi,f,g,k,p,rho,cov,0,Q,K,C,V,B,eps,sl,0,k2,Q2,eps2,sl2]))
for l in sorted(open(sys.argv[1]),key=lambda x:tuple(float(t)for t in x.split()[:4])):print(row(l))
