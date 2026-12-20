"""Check both exact envelopes against exhaustive sign masks on a test lattice."""
from fractions import Fraction as F
from itertools import product
from random import Random
from forecast import setting,later,prefix,modes,refine
from forecast_sec import params,bound,mass,regions2,split
r=Random(2603)
def area(x,y,w):
    if x*y<0:return w*max(x,y)**2/(2*abs(x-y))
    return w*max(0,x+y)/2
def brute(a,b,B,w,Q,R,x,tab,n=5):
    v,h,l,f,m=tab
    H=min(1,max(0,h+l*(1-x)));G=min(1,max(0,f+m*(1-x)))
    V=Q*w*w/(R-Q*w*w/B*(l*v*v+m*(1-v*v)))
    p=sorted(set([F(i,n) for i in range(n+1)]+[v]))
    E=[(i,j) for i,j in zip(p,p[1:])]
    def W(i,j):
        c,d=sorted((i,j))
        return c*c*(3*d-c)/6-w/B*i*i*j*j/4
    T=[[(W(i,l)-W(j,l)-W(i,k)+W(j,k)) for l,k in E] for i,j in E]
    def score(mask):
        val=sum(z*(j-i)*(a+(b-a)*(i+j)/2) for (i,j),z in zip(E,mask))
        vec=[u-(H if j<=v else G) for (_,j),u in zip(E,mask)]
        return Q*w*(val+V*sum(z*u*e for row,u in zip(T,vec) for e,z in zip(row,vec)))
    return max(map(score,product([0,1],repeat=len(E))))
r0=F('.18630')
q=r0/(1-r0);L=1/q
active=(51,62,65,70,75,81,94,118)
for n in range(1,129):
    s=[((a,b),h) for a,b,h in refine(n,modes(n,q,L))]
    if s!=list(split(n,regions2(n,q,L))):raise ArithmeticError(n)
    if (params(n) is not None)!=(setting(n) is not None) or (setting(n) is not None)!=(n==51 or 60<=n<=123):
        raise ArithmeticError('setting mismatch',n)
    if params(n) is not None:
        h,f,l,m,v=params(n)
        if (v,h,l,f,m)!=setting(n): raise ArithmeticError(n)
for i in range(120):
    row=active[i%len(active)]
    B=F(1,4);w=B*F(r.randint(12,20),20)
    R=F(r.randrange(17,32),100);Q=F(3,10)
    x=F(r.randrange(25,180),100)
    a,b=[F(r.randrange(-35,35),100) for _ in range(2)]
    val=later(a,b,B,w,Q,R,x,setting(row))
    aux=bound(a,b,B,w,Q,R,x,params(row),area)
    if val!=aux or val<brute(a,b,B,w,Q,R,x,setting(row)):raise ArithmeticError(i,row,val,aux)
    v=F(r.randrange(11),10)
    val=prefix(a,b,v,Q,R,B)
    if val!=mass(a,b,v,B,Q,R) or val<brute(a,b,B,B,Q,R,x,(v,F(1),F(0),F(0),F(0))):raise ArithmeticError(i)
print("Verified 128 row settings and 120 rational cases for each bound against exhaustive lattice masks.")
