"""Exact finite checks for the three row tests. No third party packages."""
from fractions import Fraction as R
from itertools import product
from functools import lru_cache

from pathlib import Path
from sys import argv
from mixed import check_price

# Adapted from the private 0.193 verifier. The data file contains
# upper f g k p rho nu omega Q K0 C Vactual b1 as exact decimal rationals.
if len(argv)!=16:
    raise SystemExit('Usage: python3 certify.py bands.txt r gamma Vlo Vmid Vhi sigma0 xi1 xi2 guard H D Y0 Y1 E1')
DATA = [tuple(map(R,s.split())) for s in
        Path(argv[1]).read_text().splitlines() if s.strip() and not s.lstrip().startswith('#')]
r,gamma,vlo,vmed,vhi,sigma0,xi1,xi2,guard=map(R,argv[2:11])
H,D,Y0,Y1,E1=map(R,argv[11:16])
h=xi2+guard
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

def cap(z):
    return min(D,r*sq(z-Y0)/z,E1+r*sq(z-Y1)/z)

def certify(index, lower, last, guard_price):
    global offset0,offset1
    top,f,g,k,p,rho,cov,omega,Q,K0,C,v,b1=DATA[index]
    upper=top if top else L
    eta=numerator(v,0)/(sigma0*r*q)
    E0=cost(v,R(0))[1]
    BV=r*(q+v)/(r*q+v)
    b2=R(1,2)-b1
    check(0<b1<R(1,2) and b1*10**40%1==0,"fast mesh")
    raw=R(1,2)-b1*f-b2*g
    delta=pp(raw)
    intercept=p+(m-R(1,2))*delta
    check(v in (vlo,vmed,vhi),'gain choice')
    check(0<eta<1 and sigma0*r**2>=(r*q+v)**2 and 4*E0<1,'bad branch')
    check(cov>=0,'covariance')
    check(0<f<=3 and 0<g<=3 and 0<=omega<=r*S,'weights')
    if last is None:
        check(v==vlo,'first gain')
    else:
        old_v,old_raw,old_intercept,old_omega,old_lower=last
        check(pp(-raw)>=pp(-old_raw),'negative tail coefficient')
        if v!=old_v:
            check((old_v,v) in [(vlo,vmed),(vmed,vhi)] and guard_price is None,'gain order')
            trigger=xi1 if v==vmed else xi2
            check(old_lower<=trigger-guard and lower==trigger+guard and upper>=trigger+guard,'transition coverage')
            check((intercept,omega)==(old_intercept,old_omega),'transition prices')
            if v==vhi: guard_price=intercept+omega*h
            lower=trigger-guard
        else:
            check(old_intercept+old_omega*lower>=intercept+omega*lower,'price jump')
    if lower<=Y0<=upper:
        offset0=intercept+omega*Y0 if offset0 is None else min(offset0,intercept+omega*Y0)
    if lower<=Y1<=upper:
        offset1=intercept+omega*Y1 if offset1 is None else min(offset1,intercept+omega*Y1)
    check(upper<=Y0 or omega==0,"localized monotonicity")
    check(lower<upper<=L and q<k<=BV and k<1-eta,'band')
    if raw>=0:
        penalty=S*E0
    else:
        check(v==vhi and lower>h and guard_price is not None,'negative tail band')
        budget=(lower-h)*(r*(lower-h)-(intercept+omega*lower-guard_price)/S)/lower
        check(budget>=E0-cost(v,-raw)[0],'high label guard')
        reserve=(lower-Y0)*(r*(lower-Y0)-(intercept+omega*lower-offset0)/S)/lower
        check(reserve>=cap(upper)+E0-cost(v,-raw)[0],'first threshold')
        reserve1=(lower-Y1)*(r*(lower-Y1)-(intercept+omega*lower-offset1)/S)/lower
        check(reserve1>=pp(cap(upper)-E1)+E0-cost(v,-raw)[0],'second threshold')
        penalty=R(0)
        for j0 in range(1,25):
            t=-raw/(1+2*j0*S/24)**2
            penalty+=S/24*cost(v,t)[1]
    check(0<Q<=q+v*min(1,Q/(k*sigma0)),'gain')
    check(Q*eta*L<=k,'history')
    check(K0>0 and C>=0,'surcharge')
    a=(1-b1)*g-b1*f
    check(0<=a<=g,'late slope')
    check(C<r,"variance")
    check(omega==0 and (v!=vlo or E0<=R('.0000014')),'security response cap')
    chi=R(0)
    step=R(0)
    if v==vlo:
        for cutoff in map(R,('.29','.33','.37','.41')):
            check(upper<=cutoff or lower>=cutoff,'security cut')
        chi=next((R('.02')/2**n for n,t in enumerate(('.29','.33','.37','.41')) if upper<=R(t)),R(0))
        if upper>R('.41'): step=R('.000114')
        check((m-R('.5'))*chi<=gamma*q*(b1*f+b2*g+S),'anchor')
    else:
        check(lower>=R('.44998'),'security region')
    heads=((f,f,b1,r-C),(g,a,b2,r+cov/(b2*g)))
    nprices=check_price(r,gamma,S,upper,f,g,k,Q,delta,K0,C,H*cap(lower)/D,cap(lower),b1,chi)

    def supremum(a,b,Q,rate,width):
        V=Q**2*width**3/rate
        J0=Q*chord(a,b)*4*width
        bound=J0+V/48
        C=Q*width*abs(a-b)/2
        J=V/4
        if a*b<0 and C>J:
            t=max(a,b)/abs(a-b)
            bound-=J*t*t*(1-t)**2*pp(1-J*(1-2*t)**2/(C-J/2))
        return bound

    @lru_cache(None)
    def scalar(u,w,y):
        x=2*(b1*u+b2*w)
        total=((m-R(1,2))*delta+penalty-S*(d+r*y))*y
        total+=sq(S*y-x/2)/(4*(1+q*x))-(p+omega*y)*(x-y)-(rho-cov*(w-y))*(u-w)
        if upper>Y0:
            total+=(D/H)*(sq(S*y-x/2+(D if upper>Y1 else E1)*H/D)-sq(S*y-x/2))/(4*(1+q*x))
        total+=u*C*pp((f*b1*u+g*b2*w)+S*y+chi-K0)
        total+=step+chi*((1-r)*(y-q)+R('.0000014')-x/2-R('.20')*y)
        starts=((f*b1*u+g*b2*w+S*y+chi)/f,b2*w-b1*u+(S*y+chi)/g)
        z=1-k-eta
        gap=E0/z
        for head,((F,A,B,rate),mu,o) in enumerate(zip(heads,(u,w),starts)):
            e=o-2*B*mu
            a=o-Q*A/(k*F)
            b=e-Q*(A-2*B*F)/(k*F)
            total+=mu*((sq(A)-sq(A-2*B*F))/(4*F)-F*(d+r*mu)*B)
            total+=F/4*(eta*(sq(o)-sq(e))+z*(sq(o-gap)-sq(e-gap)+4*B*gap*mu)
                        +k*(sq(a)-sq(b)))
            if mode is None or head!=0:
                total+=F*supremum(a,b,Q,rate,B)
            else:
                t=abs(mode)
                if mode<0: a,b=b,a
                mid=a+t*(b-a)
                def bump(x):
                    return Q*B*B*(x-x*x/2)**2/(2*rate)
                U,VV=bump(t),bump(1-t)
                total+=F*Q*B*(t*(U+4*chord(a-U,mid-U))+(1-t)*4*chord(mid+VV,b+VV))
        return total

    curv=(2*r*f*b1+(f+g)*b1**2/2,2*r*g*b2+(g*g/f+g)*b2**2/2+2*cov,2*r*S+S*S*(1/f+1/g)/2)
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
    pieces=[(q,L,None)]
    if 47<=index+1<=72:
        tail=-R('.18') if index+1<=51 else -R('.13')
        start=R('.71') if index+1<=59 else R('.66')
        pieces=[(q,R('.77'),R(0)),(R('.77'),R('.92'),tail),
                (R('.92'),R('1.12'),None),(R('1.12'),L,start)]
    tests=[]
    for left,right,mode in pieces:
        scalar.cache_clear()
        tests.append(boxes(((q,L),(left,right),(lower,upper))))
    count=sum(t[0] for t in tests)
    depth=max(t[1] for t in tests)
    ub=max(t[2] for t in tests)
    scalar.cache_clear()
    print(index+1,nprices,count,depth,-((-ub)*10**9//1),flush=True)
    return upper,(v,raw,intercept,omega,lower),guard_price,nprices,count,depth,ub

if __name__=='__main__':
    check(0<2*r<1 and L<5 and R(1,4)<=gamma<R(1,2),'base')
    check(1/(4*gamma**2)<=4 and 1/(2*gamma**3)<=32,'tail bounds')
    K,B=m*10**40,2**62
    check(K.denominator==1 and R(1,4)%(m/K)==0 and K>=10**38,'mesh')
    check(0<vlo<vmed<vhi<q and 0<guard and q<xi1-guard<xi1+guard<xi2-guard<h<L,'trigger')
    hmesh=m/K
    D0=R(15,B)+R(10,10**19)
    error=500*D0+R(5000,B)+8000*hmesh+2000*(R(2,B)+4*(D0+10*hmesh)/(S*guard))
    check(error<margin and hmesh==R(1,10**40) and DATA,'errors')
    check(q<Y0<Y1<h and 0<E1<=D<=H<=1,"localized cap")
    check((xi1,guard,Y0,Y1)==tuple(map(R,('.44999','.00001','.45','.68'))),'security parameters')
    T0=m-R('.5')
    check(r*T0*R('.0025')<=R('.000114') and r*T0*T0<=(1-r-R('.20'))*S*R('.03998'),'step costs')
    check(D<=H and q+2*R(13,500)/q+H<=1,'shift')
    offset0=offset1=None
    guard_price=None
    lower,last,N,M,depth_max=q,None,0,0,0
    upper=R(-10)
    for i in range(len(DATA)):
        lower,last,guard_price,n,nb,depth,ub=certify(i,lower,last,guard_price)
        upper=max(upper,ub)
        N+=n
        M+=nb
        depth_max=max(depth_max,depth)
    check(lower==L and guard_price is not None,'endpoints')
    print('PASS',r,N,M,depth_max,'max upper in billionths rounded up',-((-upper)*10**9//1))
