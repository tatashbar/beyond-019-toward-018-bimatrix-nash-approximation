"""Certificate for a mixed comparison column. Accept only by rational substitution."""
from fractions import Fraction as R
from functools import lru_cache
from bisect import bisect_left
from itertools import accumulate
@lru_cache(None, typed=True)
def table(q,gamma,chi):
    width=(1-2*gamma)/512
    pts=(i*width/(1-2*i*width) for i in range(256))
    b=R(101,4000) if type(q) is R else .02525
    def phi(t):
        legacy=4*q*t*t+2*(1/q-q)*(t*t-max(0,t-b)**2)
        a=max(0,q*q/2-t-t*t)
        base=q*(4*t+4*t*t-2*(1+q*q)*t/(1+2*t))
        return max(legacy,base-2*(1/q-q)*(a*a-max(0,a-t)**2))
    seq=tuple(max(0,phi(t)-chi) for t in pts)
    return seq,tuple(accumulate(seq,initial=0))


def verify_fold(r,V,sigma,lam_c,d,b):
    """Validate the uniform cutoff and slope for this high label."""
    q=r/(1-r)
    if not (0<r<1 and V>0 and sigma>0 and lam_c>0 and b>0 and d>=0):
        raise ArithmeticError("invalid high constants")
    def tangent(e,t):
        if not (0<e<=V and 2*e>V-r*q):
            raise ArithmeticError("tail tangent domain")
        N=(V-e)*(r*q+e)
        th=N/(sigma*r*(q+e))
        derivative=((V-r*q-2*e)*(q+e)-N)/(sigma*r*(q+e)**2)
        return th,e*((1+t)*th-t)/q,((1+t)*(th+e*derivative)-t)/q
    e=R(".051")
    th,_,D=tangent(e,0)
    if D+d*lam_c>0 or e*(1-th)>R(".211")*q:
        raise ArithmeticError("tail initial slope")
    for e,m in [(R(".03327"),0),(R(".04249"),d*lam_c)]:
        _,v,D=tangent(e,R(".044"))
        w=v-(m*(V-e) if m else d*b)
        if max(w+(D+m)*(x-e) for x in [0,V])>0:
            raise ArithmeticError("tail cost at .044")


@lru_cache(None,typed=True)
def _masses(gamma):
    half=R(1,2) if type(gamma) is R else .5
    trim=R(11,250) if type(gamma) is R else .044
    return tuple(trim/(1-j*(half-gamma)/4)**2 for j in range(1,9))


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


def _head(r,q,Q,sig,alpha,beta,segment,lm,t,h):
    # U=(1-t)P-lm. Replace tP in the witness contributions by
    # R=max(0,tP-h), selecting either affine piece in each line.
    m,d,p=1-t,1-r,1-alpha
    c=1-q*sig
    v=Q+t*c
    lines=[(-m,-h),(0,-lm-h),
           (v-1,-c*h),(v-1+p*m,-p*lm-c*h),
           (Q-1+t*(1-q)+m*(d-r*sig),-d*lm-(1-q)*h),
           (Q-t*alpha-m*beta*sig,-lm-p*h)]
    if h>0:
        lines.extend([(-1,0),(-t,-lm),(Q-1,0),(Q-1+p*m,-p*lm),
                      (Q-1+m*(d-r*sig),-d*lm),(Q-1+m*(1-beta*sig),-lm)])
    lower,upper,F=segment
    hull=_hull(lines)
    total=0
    for i,(start,a,b) in enumerate(hull):
        lo=max(lower,start)
        hi=min(upper,hull[i+1][0]) if i+1<len(hull) else upper
        if lo<hi:
            total+=(hi-lo)*(a*(lo+hi)+2*b)/(4*F)
    return total


def _bill(r,q,gamma,Q,sig,lo,hi,segments,delta,H,cap,chi,b1,M0,Q2,sig2,aneg,c,lam,t1,t2,t3=None,S0=0,S1=0,tb=None):
    """Upper bound on the unscaled bill throughout [lo,hi]."""
    alpha,beta=r*(1+1/hi),r*(1+lo)
    Tlo,Thi=1-r*(1+1/lo),1-alpha
    gap=t1-t2
    if t3 is None:t3=t2
    if tb is None:tb=t3
    change=t2-t3
    h=gap*b1*segments[0][2]
    ht=h+change*(b1*segments[0][2]+(1-2*b1)*segments[1][2]/2)
    # Lower price in first head, upper additive cost, lower tail rebate.
    l1=lam+lo*(gap*M0+change*S0)
    l2=lam-h+lo*change*S0
    lt=lam-ht
    cost=(Thi-gamma*r)*lam+(b1*gap*M0+change*(b1*S0+(1-2*b1)*S1/2))*hi*Thi
    cost+=_head(r,q,Q,sig,alpha,beta,segments[0],l1,t1,0)
    cost+=_head(r,q,Q2,sig2,alpha,beta,segments[1],l2,t2,h)
    mass=(1-t3)*delta
    slope=(1-t3)*Tlo*lo
    fixed=min(cap,slope*H)
    def clip(coef,top,intercept,first=0,last=256):
        if top<=intercept or coef==0:return min(top,intercept)
        vals,prefix=table(q,gamma,chi)
        j=bisect_left(vals,(top-intercept)/coef,first,last)
        return ((j-first)*intercept+coef*(prefix[j]-prefix[first])+(last-j)*top)/(last-first)
    u=max(0,lt-mass)
    step=min(ht,aneg*(1-t3))
    rebate=min(mass,lt)
    if step>0:
        if delta:raise ArithmeticError("unexpected tail sign")
        t=min(c,Tlo)
        y=(1-t3)*(Tlo-t)*lo
        d=min(cap,y*H)
        def block(j,removed):
            # Two multipliers held fixed across each block of 32 cells.
            a=u+min(ht,(1-t3)*max(0,aneg-removed))
            b=u+step
            top=t*a+(Tlo-t)*b
            l,r=j*32,(j+1)*32
            if a==b or t==Tlo or (t*a+d-fixed)*Tlo>=(top-fixed)*t:
                return clip(slope,top,fixed,l,r)
            return clip(slope-y,t*a,fixed-d,l,r)+clip(y,(Tlo-t)*b,d,l,r)
        rebate+=sum(block(j,w) for j,w in enumerate(_masses(gamma)))/8
    else:
        rebate+=clip(slope,Tlo*u,fixed)
    return cost-(1-2*gamma)*rebate/2


def _weight(x,ratio,limit,rate,extra,BF,betaB,minP,zM,rho=0,FT=0,zS=0):
    t=min(limit,x/rate)
    if ratio or rho:
        t=min(t,x/(ratio*BF+rho*FT),max(0,minP-x)/(minP+ratio*zM+rho*zS))
    if ratio:
        t=min(t,extra/(ratio*betaB))
    return t


def _propose(args,limits,allowance,S0=0,S1=0):
    p=tuple(map(float,args[:7]))+(tuple(tuple(map(float,s)) for s in args[7]),)+tuple(map(float,args[8:]))
    pars=tuple(map(float,limits))
    ratio,limit,rate=pars[:3]
    rho=pars[8] if len(pars)>8 else 0.
    sw,bw=float(S0),float(S1)
    ceiling=None if allowance is None else float(allowance)
    def fun(x):
        t=_weight(x,*pars)
        t2=t*(1-ratio);t3=t*(1-ratio-rho)
        cost=_bill(*p,x,t,t2,t3,sw,bw)
        if ceiling is not None:
            over=_bill(*p,x,0.,0.)-ceiling
            if over>0 and ceiling>0:
                mid=_bill(*p,x,.8*t,.8*t2,.8*t3,sw,bw,t3)
                cost=min(cost+over**2/(4*ceiling),max(cost,mid-.2*ceiling,over-ceiling))
            elif ceiling<=0:
                cost=max(cost,over)
        return cost
    left,right=0.,3.
    golden=.6180339887498949
    x=right*(1-golden)
    y=right*golden
    fx,fy=fun(x),fun(y)
    for _ in range(26):
        if fx<fy:
            right,y,fy=y,x,fx
            x=right-(right-left)*golden
            fx=fun(x)
        else:
            left,x,fx=x,y,fy
            y=left+(right-left)*golden
            fy=fun(y)
    x=min((0.,(left+right)/2,min(3.,rate*limit)),key=fun)
    return R(round(x*2**30),2**30),fun(x)


def check_price(r,gamma,S,upper,f,g,k,Q,delta,K0,C,H,cap,b1,chi,ratio,share,extra,k2=None,Q2=None,Vmax=None,lower=None):
    """Return the number of certified closed leaves covering [q,k/r-1]."""
    r,gamma,S,upper,f,g,k,Q,delta,K0,C,H,cap,b1,chi,ratio,share,extra=map(
        R,(r,gamma,S,upper,f,g,k,Q,delta,K0,C,H,cap,b1,chi,ratio,share,extra))
    q=r/(1-r)
    sig=Q/k
    k2=k if k2 is None else R(k2)
    Q2=Q if Q2 is None else R(Q2)
    c=R(1) if Vmax is None else R(Vmax)/q
    if not (0<k2<=k and sig<=Q2/k2<=1 and (Q2/k2)*(k/r-1)<=1 and c>=0):
        raise ArithmeticError("second interval or tail constant")
    sig2=Q2/k2
    b2=R(1,2)-b1
    A=(1-b1)*g-b1*f
    minP=(1-2*b1)*f
    M0=share*K0
    Mmax=b2*g/q+S*upper+chi
    Kmax=b1*f/q+max(Mmax,M0)
    segments=((minP,f,f),(max(R(0),A-2*b2*g),A,g))
    if not (0<r<R(1,2) and R(1,4)<=gamma<R(1,2) and q<=upper<=1/q
            and q<k/r-1<=1/q and 0<sig<=1 and sig*(k/r-1)<=1
            and 0<f<=3 and 0<g<=3 and A>=0 and S==1/(4*gamma)-R(1,2)
            and K0>0 and 0<=C<r and 0<=cap<=H and 0<b1<R(1,2)
            and delta==max(0,R(1,2)-f*b1-g*b2) and 0<=chi<=R(1,50)
            and 0<=ratio<=1 and share>=0 and ratio*share<1 and extra>=0):
        raise ValueError('invalid mixed price parameters')
    grid=table(q,gamma,R(0))[0]
    if not ((1+R(101,2000))**2-1<=2*q*q and 3*q+H<=1):
        raise ArithmeticError('shift or range')
    if chi>0 and (cap or H or (1-2*gamma)*sum(min(chi,x) for x in grid)<512*chi/5):
        raise ArithmeticError('security transfer')

    aneg=max(R(0),f*b1+g*b2-R(1,2))
    if aneg>0:c=R(".211") # verify_fold is checked by certify.py
    choices=[R(0)]
    if (ratio,share,extra)==(R('.45'),R('.425'),R('.009')):choices.extend([R('.20'),R('.34')])
    if ratio:
        for i in (0,10,-10,20,-20,5,-5):
            eta=ratio+R(i,100)
            if 0<eta<=1 and eta*share<1: choices.append(eta)
    S0=S1=R(0)
    pairs=[(eta,R(0)) for eta in choices]
    if lower is not None and aneg>0 and chi==0:
        S0=S*R(lower)
        S1=S*upper
        if not 0<=S0<=S1: raise ValueError('tail average limits')
        extra_pairs=[]
        for eta in (ratio,R('.45'),R('.35'),R('.5'),R('.25'),R('.55')):
            for rho in (1-eta,R('.4'),R('.2'),R('.1')):
                pair=(eta,rho)
                if 0<rho<=1-eta and pair not in extra_pairs: extra_pairs.append(pair)
        pairs=pairs[:1]+extra_pairs[:3]+pairs[1:]+extra_pairs[3:]
        pairs.extend((R(j,100),R(0)) for j in (40,39,41,44,42,43,46,47,48,49,51,52,53,54))
    if ratio and not aneg and upper>R('.823'):pairs.extend((R(j,100),R(0)) for j in (45,35,50,25,55,40,42,44,46,48,52,54,56,58,60,62,64,66,68,70,39,41,43,47,49,51,53,37,38,36))
    FT=b1*f+b2*g
    def cover(lo,hi,depth):
        args=(r,q,gamma,Q,sig,lo,hi,segments,delta,H,cap,chi,b1,M0,Q2,sig2,aneg,c)
        cz=max(1/lo**2+1/lo,r*(1+1/lo)/q)
        betaB=b1*r*(1+hi)
        # On a broad failed interval, prefer subdivision over a long search.
        # At fine scales use the full proposal list.
        for i,(eta,rho) in enumerate(pairs):
            if (aneg>0 or upper>R('.823')) and (depth<5 and i>=1 or depth<8 and i>=4 or depth<10 and i>=10):break
            net=K0-eta*M0-rho*S0
            if net<=0:continue
            allow=C*net if K0<Kmax else None
            tcap=min(R(1),sig/cz)
            if 0<eta<1:tcap=min(tcap,R(".135")/(1-eta))
            limits=(eta,tcap,hi*net,extra,b1*f,betaB,minP,hi*max(Mmax,M0),rho,FT,hi*S1)
            lam,estimate=_propose(args,limits,allow,S0,S1)
            if estimate>1e-8:
                continue
            t1=R(_weight(lam,*limits))
            gap=eta*t1
            t2=t1-gap
            shift=rho*t1
            t3=t2-shift
            if not (0<=eta<=1 and 0<=rho<=1-eta and 0<=lam<=3
                    and 0<=t3<=t2<=t1<=1 and t1*cz<=sig and (not gap or t2<=R('.135'))
                    and lam>=hi*t1*net and lam>=gap*b1*f+shift*FT and gap*betaB<=extra
                    and (not gap+shift or lam+hi*(gap*max(Mmax,M0)+shift*S1)<=(1-t1)*minP)):
                raise ArithmeticError('price constraints')
            bill=_bill(*args,lam,t1,t2,t3,S0,S1)
            alt=_bill(*args,lam,R(0),R(0)) if allow is not None else R(0)
            if type(bill) is not R or type(alt) is not R:
                raise TypeError('price not rational')
            if bill<=0 and (allow is None or alt<=allow or 4*allow*bill+(alt-allow)**2<=0):
                if aneg>0 and i:pairs.insert(0,pairs.pop(i))
                return 1
            if bill<=0 and allow is not None and alt<=2*allow:
                x=R(4,5)
                mid=_bill(*args,lam,t1*x,t2*x,t3*x,S0,S1,t3)
                if type(mid) is R and 5*mid<=allow:
                    if aneg>0 and i:pairs.insert(0,pairs.pop(i))
                    return 1
        if depth>=32:
            raise ArithmeticError(('unresolved price',lo,hi,estimate))
        mid=(lo+hi)/2
        return cover(lo,mid,depth+1)+cover(mid,hi,depth+1)
    return cover(q,k/r-1,0)
