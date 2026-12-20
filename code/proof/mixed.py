"""Certificate for a mixed comparison column. Accept only by rational substitution."""
from fractions import Fraction as R
from functools import lru_cache
from bisect import bisect_left
from itertools import accumulate
@lru_cache(None)
def table(q,gamma):
    width=(1-2*gamma)/128
    pts=(i*width/(1-2*i*width) for i in range(64))
    b=R(13,500) if type(q) is R else .026
    seq=tuple(4*q*t*t+2*(1/q-q)*(t*t-max(0,t-b)**2) for t in pts)
    return seq,tuple(accumulate(seq,initial=0))


def _hull(lines):
    """Upper envelope on the positive half-line as (start,slope,intercept)."""
    result = []
    for a,b in sorted(lines):
        while result:
            left,c,d = result[-1]
            if c < a and (a-c)*left < d-b:
                start = (d-b)/(a-c)
                break
            result.pop()
        else:
            start = 0
        result.append((start,a,b))
    return result


def _bill(r,q,gamma,alpha,beta,Q,sigma,segments,delta,lower,Hmax,Dmax,chi,lam,tau):
    """The prices include the W=0 and W=sigma P endpoints of the comparison."""
    m = 1-tau
    d = 1-r
    p = 1-alpha
    v = Q+tau*(1-q*min(1,sigma))
    hull = _hull([(tau-1,0),(0,-lam),
                  (v-1,0),(v-1+p*m,-p*lam),
                  (Q-1+tau*(1-q)+m*(d-r*sigma),-d*lam),
                  (Q-tau*alpha-m*beta*sigma,-lam)])
    pl=1-r*(1+1/lower)
    # p=1−alpha and zp increase in z. If lambda < m delta, no rebate.
    t=m*delta
    slope=lower*pl*m
    cap=pl*max(0,lam-t)
    fixed=min(Dmax,slope*Hmax)
    rebate=min(cap,fixed)
    if not chi and slope>0 and cap>fixed:
        seq,prefix=table(q,gamma)
        j=bisect_left(seq,(cap-fixed)/slope)
        rebate=(j*fixed+slope*prefix[j]+(64-j)*cap)/64
    cost=(p-gamma*r)*lam-(1-2*gamma)*(min(t,lam)+rebate)/2
    for i,(start,a,b) in enumerate(hull):
        for lower,upper,F in segments:
            lo = max(lower,start)
            hi = min(upper,hull[i+1][0]) if i+1<len(hull) else upper
            if lo < hi:
                cost += (hi-lo)*(a*(lo+hi)+2*b)/(4*F)
    return cost


def _propose(args,cap,D,allowance):
    """Floating point proposes a price. No lower or upper bound relies on it."""
    p = tuple(map(float,args[:7]))+(tuple(tuple(map(float,s)) for s in args[7]),)+tuple(map(float,args[8:]))
    C,H = float(cap),float(D)
    ceiling = None if allowance is None else float(allowance)
    def fun(lam):
        bill = _bill(*p,lam,min(C,lam/H))
        if ceiling is not None:
            bill = max(bill,_bill(*p,lam,0.)-ceiling)
        return bill
    left,right = 0.,3.
    for _ in range(30):
        x,y = (2*left+right)/3,(left+2*right)/3
        if fun(x)<fun(y):
            right=y
        else:
            left=x
    x = min((0.,(left+right)/2,min(3.,H*C)),key=fun)
    return R(round(x*2**30),2**30),fun(x)


def check_price(r,gamma,S,upper,f,g,k,Q,delta,K0=None,C=0,H=0,D=0,b1=R(1,4),chi=0):
    """Cover [q,k/r−1]. Inputs are rational, b1 is the first head length."""
    r,gamma,S,upper,f,g,k,Q,delta=map(R,(r,gamma,S,upper,f,g,k,Q,delta))
    q=r/(1-r)
    grid=table(q,gamma)[0]
    if not ((1+R(26,500))**2-1<=2*q*q and q+2*R(13,500)/q+H<=1):
        raise ArithmeticError('shift or range')
    if chi>0 and (D or H or (1-2*gamma)*sum(min(chi,x) for x in grid)<128*chi/5):
        raise ArithmeticError('security transfer')
    sig=Q/k
    b2=R(1,2)-b1
    Kmax=(f*b1+g*b2)/q+S*upper+chi
    K=R(K0) if K0 is not None else Kmax
    C,Hmax,Dmax=map(R,(C,H,D))
    allowance=K*C if K<Kmax else None
    A=(1-b1)*g-b1*f
    segments=((f-2*b1*f,f,f),(max(R(0),A-2*b2*g),A,g))
    if not (0<r<R(1,2) and 0<gamma<R(1,2) and q<=upper<=1/q
            and q<k/r-1<=1/q and 0<sig<=1 and sig*(k/r-1)<=1 and f>0 and g>0 and A>=0
            and S>0 and K>0 and C>=0 and 0<=Dmax<=Hmax and 0<b1<R(1,2) and delta==max(0,R(1,2)-f*b1-g*b2)):
        raise ValueError('invalid mixed price parameters')
    def cover(lo,hi,depth):
        a,b=r*(1+1/hi),r*(1+lo)
        cap=min(R(1),sig/max(1/lo**2+1/lo,r*(1+1/lo)/q))
        D=hi*K
        args=(r,q,gamma,a,b,Q,sig,segments,delta,lo,Hmax,Dmax,chi)
        lam,value=_propose(args,cap,D,allowance)
        tau=min(cap,lam/D)
        if not (0<=lam<=3 and 0<=tau<=1 and tau*max(1/lo**2+1/lo,r*(1+1/lo)/q)<=sig
                and tau*D<=lam):
            raise ValueError('invalid proposed prices')
        if value<=1e-9:
            bill = _bill(*args,lam,tau)
            alt = _bill(*args,lam,R(0)) if allowance is not None else R(0)
            if type(bill) is not R or type(alt) is not R:
                raise TypeError('price not rational')
            if bill<=0 and (allowance is None or alt<=allowance):
                return 1
        if depth>=30:
            raise ArithmeticError(('unresolved price',lo,hi,lam,tau,value))
        mid=(lo+hi)/2
        return cover(lo,mid,depth+1)+cover(mid,hi,depth+1)
    return cover(q,k/r-1,0)
