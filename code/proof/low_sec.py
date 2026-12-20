"""Independent low-label checks. Float optimization locates candidates.
Recompute all accepting leaf inequalities in exact arithmetic.
"""
from fractions import Fraction as F
from itertools import accumulate
from bisect import bisect_left
from price_sec import hull,head_total
from joint_sec import common2

ZERO=F(0)
SHIFT=F('0.02525')
PARTS=256
KNOT=F('.34')


def require(test,reason):
    if not test:
        raise ArithmeticError(reason)


def low_head(Fi,A,length,rate,row,label,area,change,sign_term):
    """Low labels use both switches in the same variance budget."""
    k=row.k+row.ratio
    s=row.Q/row.k
    sl=row.share
    z=1-k-label.eta
    require(Fi>=A>=2*length*Fi>0 and z>0 and 0<sl<s<=1,'two hinge geometry')
    require(row.ratio>0 and row.extra==0 and 0<rate,'two hinge rates')
    wh=(row.Q-k*sl)/(s-sl)
    weights=((s,wh),(sl,k-wh))
    require(0<=wh<=k and sum(u*v for u,v in weights)==row.Q,'two hinge weights')
    gap=label.bounds(ZERO)[1]/z
    B=A-2*length*Fi
    def evaluate(start,mu,prediction=None):
        finish=start-2*length*mu
        ans=mu*area(A,B,length)/Fi+z*gap*mu*length
        ans+=(label.eta*change(start,finish)+z*change(start-gap,finish-gap))/4
        for sig,w in weights:
            a=start-sig*A/Fi
            b=finish-sig*B/Fi
            ans+=w*change(a,b)/4
            if prediction is None:
                ans+=w*sig/row.Q*sign_term(a,b,length,length,row.Q,rate,None)
        if prediction is not None:
            ans+=common2(prediction,start,mu,length,row.Q,rate,weights)
        return Fi*ans
    return evaluate


def exact_integral(lines,heads):
    """Intersect each pair of affine inequalities to find active pieces."""
    lines=set(lines)
    answer=ZERO
    for lo,hi,speed in heads:
        covered=ZERO
        for slope,base in lines:
            a,b=lo,hi
            for u,v in lines:
                if slope==u:
                    if v>base: b=a
                elif u>slope:
                    b=min(b,(base-v)/(u-slope))
                else:
                    a=max(a,(v-base)/(slope-u))
                if a>=b: break
            if b>a:
                answer+=(b-a)*(2*base+slope*(a+b))/(2*speed)
                covered+=b-a
        require(covered==hi-lo,'uncovered prices')
    return answer


def objective(r,gamma,q,k,Q,sl,delta,K,C,H,cap,l,u,heads,grid,exact):
    """Signed bill maximized over the three interpolation anchors."""
    knot=KNOT if exact else float(KNOT)
    z=ZERO if exact else 0.
    s=Q/k[0]
    kfull=k[1]
    length=1/2-gamma if not exact else F(1,2)-gamma
    al=r*(1+1/l)
    T=1-r*(1+1/u)
    Tsmall=max(z,T-q/u)
    Tmin=1-al
    beta=r*(1+l)
    slope=1/(l*l)+1/l
    other,high,small=k[2]/k[3],k[2],k[5]
    ceiling=min(sl,small,min(s,other)/max(slope,al/q))
    if exact:
        require(0<=Tmin<=T<1 and ceiling>0,'price slope range')
    prefix=tuple(accumulate(grid,initial=z))
    def charge(lam,tau):
        m=1-tau
        answer=lam*(T-r*gamma)
        for hi,top0,bot,full,segment in [(s,Q,sl,kfull,heads[0]),(other,high,small,k[4],heads[1])]:
            lines=[(-m,z),(z,-lam)]
            for sig,J,low in [(hi,top0,False),(bot,full*bot,True)]:
                loss=z if not low else max(z,tau*al-bot*q,u*r*max(z,tau*slope-bot)**2/(4*bot))
                base=J+tau*(1-q*sig)-1
                mid=J+tau*(1-q)-1
                lines.extend([(base,z),(base+Tsmall*m,-Tsmall*lam),
                              (mid+T*m,-T*lam),(mid+m*(1-r-r*sig),-(1-r)*lam),
                              (J+loss-tau*(1-T)-m*beta*sig,-lam)])
            answer+=exact_integral(lines,[segment]) if exact else head_total(hull(lines),[segment])
        top=Tmin*max(z,lam-m*delta)
        slope0=Tmin*m*l
        fixed=min(cap,slope0*H)
        if not slope0 or top<=fixed:
            rebate=top
        else:
            i=bisect_left(grid,(top-fixed)/slope0)
            rebate=((PARTS-i)*top+i*fixed+slope0*prefix[i])/PARTS
        return answer-length*(min(lam,m*delta)+rebate)
    def evaluate(lam):
        if exact:require(F(0)<=lam<=3,'price range')
        terms=[]
        for factor,allowance in ((1,z),(1+knot,knot/(1+knot)),(None,1+2*knot)):
            tau=z if factor is None else min(ceiling,lam/(u*K*factor))
            if exact:
                require(0<=tau<=ceiling and (tau==0 if factor is None else tau*u*K*factor<=lam),'anchor weight')
            terms.append(charge(lam,tau)-C*K*allowance)
        return max(terms)
    return evaluate


def propose(args,k,heads,grid):
    parser=tuple(map(float,args))
    evaluate=objective(*parser[:3],tuple(map(float,k)),*parser[3:],heads,grid,False)
    a,b=0.,3.
    mu=.6180339887498949
    x=b-mu*(b-a)
    y=a+mu*(b-a)
    p,t=evaluate(x),evaluate(y)
    for _ in range(24):
        if p<t:
            b,y,t=y,x,p
            x=b-mu*(b-a)
            p=evaluate(x)
        else:
            a,x,p=x,y,t
            y=a+mu*(b-a)
            t=evaluate(y)
    score,best=min((p,x),(t,y),(evaluate(0.),0.))
    return score,F(round(best*2**34),2**34)


def low_price(label,row,gamma,H,cap,chi):
    r=label.r
    q=r/(1-r)
    length=F(1,2)-gamma
    k=(row.k,row.k+row.ratio,row.Q2,row.k2,row.k2+row.ratio2,row.share2)
    require(q<k[3]<k[4]<=r*(q+row.v)/(r*q+row.v) and k[4]<1-label.eta,'second price breakpoints')
    require(0<k[5]<k[2]/k[3]<=1 and k[5]<=F(1,2) and k[5]*k[4]<=q and k[5]*k[4]<k[2],'second price switches')
    require(q<k[0]<k[1]<=r*(q+row.v)/(r*q+row.v) and k[1]<1-label.eta,'price breakpoints')
    s,sl=row.Q/k[0],row.share
    require(0<sl<s<=1 and sl<=F(1,2) and sl*k[1]<=q and sl*k[1]<row.Q and row.extra==0,'price switches')
    require(row.K>0 and 0<=row.fee<r and 0<=cap<=H and 0<=chi<=F('.02'),'fee and shifts')
    require(2*SHIFT*(1+SHIFT)<=q*q and 3*q+H<=1,'tail ceiling')
    def transfer(j):
        time=length*j/PARTS
        t=time/(1-2*time)
        b=min(SHIFT,t)
        a=max(0,q*q/2-t-t*t)
        return max(4*q*t*t+2*(1/q-q)*b*(2*t-b),q*(4*t+4*t*t-2*(1+q*q)*t/(1+2*t))-2*(1/q-q)*(a*a-max(0,a-t)**2))
    full=tuple(transfer(j) for j in range(PARTS))
    if chi:
        require(cap==H==0 and length*sum(min(chi,t) for t in full)/PARTS>=chi/5,'security')
    grid=tuple(max(ZERO,t-chi) for t in full)
    gridf=tuple(map(float,grid))
    heads=((row.f*(1-2*row.b),row.f,2*row.f),(row.A-2*row.g*row.c,row.A,2*row.g))
    require(all(0<=left<right<=speed/2 for left,right,speed in heads),'nonnegative heads')
    headsf=tuple(tuple(map(float,line)) for line in heads)
    queue=[(q,max(k[1],k[4])/r-1,0)]
    require(q<queue[0][1]<=1/q,'full slope range')
    passed=0
    while queue:
        l,u,depth=queue.pop()
        args=(r,gamma,q,row.Q,sl,max(ZERO,row.raw),row.K,row.fee,H,cap,l,u)
        score,lam=propose(args,k,headsf,gridf)
        if score<=1.e-7:
            bill=objective(*args[:3],k,*args[3:],heads,grid,True)(lam)
            require(isinstance(bill,F),'non-rational bill')
            if bill<=0:
                passed+=1
                continue
        require(depth<34,('price failure',l,u,score))
        m=(l+u)/2
        queue.extend([(l,m,depth+1),(m,u,depth+1)])
    return passed
