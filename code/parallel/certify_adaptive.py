"""Exact finite checks for the three row tests. No third party packages."""
from fractions import Fraction as R
from itertools import product
from functools import lru_cache

from pathlib import Path
from sys import argv
from mixed import check_price

# Adapted from the private 0.193 verifier. The data file contains
# upper f g k p rho nu omega Q K0 C Vactual as exact decimal rationals.
if len(argv)!=9:
    raise SystemExit('Usage: python3 certify_adaptive.py bands.txt r gamma Vlo Vhi sigma0 trigger guard')
DATA = [tuple(map(R,s.split())) for s in
        Path(argv[1]).read_text().splitlines() if s.strip() and not s.lstrip().startswith('#')]
r,gamma,vlo,vhi,sigma0,trigger,guard=map(R,argv[2:9])
h=trigger+guard
q, m, d = r/(1-r), 1-gamma, r*(1+gamma)
L, S = 1/q, 1/(4*gamma)-R(1,2)
margin = R(1,10**6)

def check(ok, message):
    if not ok:
        raise ValueError(message)

def pp(x):
    return max(x, R(0))

def sq(x):
    return pp(x)**2

def chord(a,b):
    if a*b < 0:
        return max(a,b)**2/(8*abs(a-b))
    return (pp(a)+pp(b))/8

def numerator(v,e):
    return (v-e)*(r*q+e)+sq((v-r*q)/2-e)

@lru_cache(None)
def cost(v,t):
    """Return a lower and an upper bound on max (1-r)e [(1+t)theta(e)-t]/r by a rational tangent."""
    check(t>=0,'cost argument')
    lo,hi=R(0),v
    for _ in range(22):
        e=(lo+hi)/2
        n=numerator(v,e)
        dn=min(0,v-r*q-2*e)
        coef=(1+t)/(sigma0*r)
        value=coef*n*e/(q+e)-e*t
        slope=coef*(n*q/(q+e)**2+dn*e/(q+e))-t
        if slope>=0:
            lo=e
        else:
            hi=e
    bound=(1-r)/r*(value+slope*((hi if slope>=0 else lo)-e))
    return (1-r)/r*value, R(-((-bound)*10**12//1),10**12)

def certify(index, lower, last, guard_price):
    top,f,g,k,p,rho,cov,omega,Q,K0,C,v=DATA[index]
    upper=top if top else L
    eta=numerator(v,0)/(sigma0*r*q)
    E0=cost(v,R(0))[1]
    BV=r*(q+v)/(r*q+v)
    raw=R(1,2)-(f+g)/4
    delta=pp(raw)
    intercept=p+(m-R(1,2))*delta
    check(v in (vlo,vhi),'gain choice')
    check(0<eta<1 and sigma0*r**2>=(r*q+v)**2 and 4*E0<1,'bad branch')
    check(cov>=0,'covariance')
    check(0<f<=3 and 0<g<=3 and 0<=omega<=r*S,'weights')
    if last is None:
        check(v==vlo,'first gain')
    else:
        old_v,old_raw,old_intercept,old_omega,old_lower=last
        check(pp(-raw)>=pp(-old_raw),'negative tail coefficient')
        if v!=old_v:
            check(old_v==vlo and v==vhi and guard_price is None,'gain order')
            check(old_lower<=trigger-guard and lower==h and upper>=h,'transition coverage')
            check((intercept,omega)==(old_intercept,old_omega),'transition prices')
            guard_price=intercept+omega*h
            lower=trigger-guard
        else:
            check(old_intercept+old_omega*lower>=intercept+omega*lower,'price jump')
    check(lower<upper<=L and q<k<=BV and k<1-eta,'band')
    if raw>=0:
        penalty=S*E0
    else:
        check(v==vhi and lower>h and guard_price is not None,'negative tail band')
        budget=(lower-h)*(r*(lower-h)-(intercept+omega*lower-guard_price)/S)/lower
        check(budget>=E0-cost(v,-raw)[0],'guard budget')
        penalty=R(0)
        for j0 in range(1,25):
            t=-raw/(1+2*j0*S/24)**2
            penalty+=S/24*cost(v,t)[1]
    check(0<Q<=q+v*min(1,Q/(k*sigma0)),'gain')
    check(Q*eta*L<=k,'history')
    check(K0>0 and C>=0,'surcharge')
    a=(3*g-f)/4
    check(0<=a<=g,'late slope')
    heads=((f,f,Q,0),(g,a,Q,0))
    nprices=check_price(r,gamma,S,upper,f,g,k,Q,delta,K0,C)

    def supremum(a,b,Q,rate):
        V=Q**2/(64*rate)
        bound=Q*chord(a,b)+V/48
        C=Q*abs(a-b)/8
        J=V/4
        if a*b<0 and C>J:
            t=max(a,b)/abs(a-b)
            bound-=J*t*t*(1-t)**2*pp(1-J*(1-2*t)**2/(C-J/2))
        return bound

    @lru_cache(None)
    def scalar(u,w,y):
        x=(u+w)/2
        total=((m-R(1,2))*delta+penalty-S*(d+r*y))*y
        total+=sq(S*y-x/2)/(4*(1+q*x))-(p+omega*y)*(x-y)-(rho-cov*(w-y))*(u-w)
        total+=L*C*pp((f*u+g*w)/4+S*y-K0)
        starts=((f*u+g*w+4*S*y)/(4*f),(w-u)/4+S*y/g)
        z=1-k-eta
        gap=E0/z
        for (F,A,Q,T),mu,o,rate in zip(heads,(u,w),starts,(r,r+4*cov/g)):
            e=o-mu/2
            a=o-(Q*A+T)/(k*F)
            b=e-(Q*(A-F/2)+T)/(k*F)
            total+=mu*((sq(A)-sq(A-F/2))/(4*F)-F*(d+r*mu)/4)
            total+=F/4*(eta*(sq(o)-sq(e))+z*(sq(o-gap)-sq(e-gap)+gap*mu)
                        +k*(sq(a)-sq(b)))
            total+=F*supremum(a,b,Q,rate)
        return total

    curv=(r*f/2+(f+g)/32,r*g/2+(g*g/f+g)/32+2*cov,2*r*S+S*S*(1/f+1/g)/2)
    def boxes(box,dep=0):
        vals=[c*(hi-lo)**2 for (lo,hi),c in zip(box,curv)]
        mx=max(scalar(*point) for point in product(*box))
        if mx+sum(vals)/8 <= -margin:
            return 1,dep,mx+sum(vals)/8
        check(dep<55 and mx<=-margin,('box unresolved',index+1,box,mx))
        i=vals.index(max(vals))
        lo,hi=box[i]
        mid=(lo+hi)/2
        n,depth,uppers=zip(*(boxes(box[:i]+(half,)+box[i+1:],dep+1)
                      for half in ((lo,mid),(mid,hi))))
        return sum(n),max(depth),max(uppers)
    count,depth,ub=boxes(((q,L),(q,L),(lower,upper)))
    scalar.cache_clear()
    print(index+1,nprices,count,depth,-((-ub)*10**9//1),flush=True)
    return upper,(v,raw,intercept,omega,lower),guard_price,nprices,count,depth,ub

if __name__=='__main__':
    check(0<2*r<1 and L<5 and R(1,4)<=gamma<R(1,2),'base')
    check(1/(4*gamma**2)<=4 and 1/(2*gamma**3)<=32,'tail bounds')
    K,B=m*10**40,2**62
    check(K.denominator==1 and R(1,4)%(m/K)==0 and K>=10**38,'mesh')
    check(0<vlo<vhi<q and 0<guard and q<trigger-guard<h<L,'trigger')
    hmesh=m/K
    D0=R(15,B)+R(10,10**19)
    error=500*D0+R(5000,B)+8000*hmesh+2000*(R(2,B)+4*(D0+10*hmesh)/(S*guard))
    check(error<margin and hmesh==R(1,10**40) and DATA,'errors')
    guard_price=None
    lower,last,N,M,D=q,None,0,0,0
    upper=R(-10)
    for i in range(len(DATA)):
        lower,last,guard_price,n,nb,depth,ub=certify(i,lower,last,guard_price)
        upper=max(upper,ub)
        N+=n
        M+=nb
        D=max(D,depth)
    check(lower==L and guard_price is not None,'endpoints')
    print('PASS',r,N,M,D,'max upper in billionths rounded up',-((-upper)*10**9//1))
