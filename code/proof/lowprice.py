"""Rational low-band verifier. Numeric search proposes only lambda."""
from fractions import Fraction as R
from bisect import bisect_left
from newprice import table,_hull

def _integral(lines,segments):
    hull=_hull(lines)
    total=0
    for i,(start,a,b) in enumerate(hull):
        for lower,upper,F in segments:
            lo=max(lower,start)
            hi=min(upper,hull[i+1][0]) if i+1<len(hull) else upper
            if lo<hi:
                total+=(hi-lo)*(a*(lo+hi)+2*b)/(4*F)
    return total

def _policy(r,q,gamma,Q,s,sl,jl,K,C,segments,delta,H,cap,chi,second,lo,hi):
    alpha,beta=r*(1+1/hi),r*(1+lo)
    aminus=r*(1+1/lo)
    t2=1/lo**2+1/lo
    cz=max(t2,aminus/q)
    Tlo,T,Tp=1-aminus,1-alpha,max(0,1-alpha-q/hi)
    vals,prefix=table(q,gamma,chi)
    if len(vals)!=256: raise ValueError("unexpected grid")
    lim=min(sl,s/cz,second[2],second[1]/cz)
    def bill(lam,t):
        b=1-t;d=1-r
        cost=(T-gamma*r)*lam
        for (Q1,s1,sl1,jl1),interval in zip(((Q,s,sl,jl),second),segments):
            lines=[(-b,0),(0,-lam)]
            addon=max(0,t*aminus-sl1*q,hi*r*max(0,t*t2-sl1)**2/(4*sl1))
            for sig,J,Z in ((s1,Q1,0),(sl1,jl1,addon)):
                v=J+t*(1-q*sig)
                lines.extend([(v-1,0),(v-1+Tp*b,-Tp*lam),
                              (J+t*(1-q)-1+T*b,-T*lam),
                              (J-1+t*(1-q)+b*(d-r*sig),-d*lam),
                              (J+Z-t*alpha-b*beta*sig,-lam)])
            cost+=_integral(lines,[interval])
        mass=b*delta
        slope=b*Tlo*lo
        top=Tlo*max(0,lam-mass)
        fixed=min(cap,slope*H)
        rebate=min(top,fixed)
        if slope>0 and top>fixed:
            j=bisect_left(vals,(top-fixed)/slope)
            rebate=(j*fixed+slope*prefix[j]+(256-j)*top)/256
        return cost-(1-2*gamma)*(min(mass,lam)+rebate)/2
    def test(lam):
        x=lam/(K*hi)
        return max(bill(lam,min(x,lim)),
                   bill(lam,min(x*50/67,lim))-C*K*17/67,
                   bill(lam,0)-C*K*42/25)
    return test

def low_price(r,gamma,S,upper,f,g,k,Q,delta,K,C,H,cap,b1,chi,eps,sl,extra,k2,Q2,eps2,sl2):
    (r,gamma,S,upper,f,g,k,Q,delta,K,C,H,cap,b1,chi,eps,sl,extra)=map(
        R,(r,gamma,S,upper,f,g,k,Q,delta,K,C,H,cap,b1,chi,eps,sl,extra))
    k2,Q2,eps2,sl2=map(R,(k2,Q2,eps2,sl2))
    q=r/(1-r);s=Q/k
    s2=Q2/k2
    if not (k2>0 and eps2>0 and 0<sl2<s2<=1 and sl2<=R(1,2) and (k2+eps2)*sl2<Q2
            and (k2+eps2)*sl2<=q and q<(k2+eps2)/r-1<=1/q):
        raise ValueError("invalid second low price")
    second=Q2,s2,sl2,(k2+eps2)*sl2
    b2=R(1,2)-b1
    A=(1-b1)*g-b1*f
    seg=(((1-2*b1)*f,f,f),(A-2*b2*g,A,g))
    if not (0<r<R(1,2) and R(1,4)<=gamma<R(1,2) and q<=upper<=1/q
            and q<(k+eps)/r-1<=1/q and 0<sl<s<=1 and sl<=R(1,2) and eps>0 and (k+eps)*sl<Q and (k+eps)*sl<=q
            and k>0 and extra==0 and min(f,g)>0 and A>=2*b2*g and S==1/(4*gamma)-R(1,2)
            and K>0 and 0<=C<r and 0<=cap<=H and 0<b1<R(1,2)
            and delta==max(0,R(1,2)-f*b1-g*b2) and 0<=chi<=R(1,50)):
        raise ValueError("invalid low price parameters")
    grid=table(q,gamma,R(0))[0]
    if not ((1+R(202,4000))**2-1<=2*q*q and 3*q+H<=1):
        raise ArithmeticError("shift or range")
    if chi>0 and (cap or H or (1-2*gamma)*sum(min(chi,x) for x in grid)<512*chi/5):
        raise ArithmeticError("security transfer")
    args=r,q,gamma,Q,s,sl,(k+eps)*sl,K,C,seg,delta,H,cap,chi
    num=tuple(map(float,args[:9]))+(tuple(tuple(map(float,z)) for z in seg),)+tuple(map(float,args[10:]))
    def cover(lo,hi,depth):
        obj=_policy(*num,tuple(map(float,second)),float(lo),float(hi))
        left,right=0.,3.
        for _ in range(30):
            x=(2*left+right)/3;y=(left+2*right)/3
            if obj(x)<obj(y): right=y
            else: left=x
        lam=R(round((left+right)*2**29),2**30)
        if obj(float(lam))<=1e-8:
            if not 0<=lam<=3: raise ValueError("lambda")
            score=_policy(*args,second,lo,hi)(lam)
            if type(score) is not R: raise TypeError("price not rational")
            if score<=0:return 1
        if depth>=32: raise ArithmeticError(("unresolved low price",lo,hi,obj(float(lam))))
        mid=(lo+hi)/2
        return cover(lo,mid,depth+1)+cover(mid,hi,depth+1)
    return cover(q,max(k+eps,k2+eps2)/r-1,0)
