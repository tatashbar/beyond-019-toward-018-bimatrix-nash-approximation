"""Independent mixed price verifier.

Public routine check_price uses fractions. A floating-point search proposes
two numbers only. Acceptance recomputes all inequalities over Q, with the
exact trapezoid rule on each affine piece of the upper envelope.
"""
from fractions import Fraction as R

def demand(test, msg):
    if not test:
        raise ArithmeticError(msg)

def lines(r, q, Q, sig, alpha, beta, lam, tau):
    """The full integrand including the common -P. A pair is slope, intercept."""
    h = 1 - tau
    common = Q - 1
    t = tau * max(1-q,1-q*sig)
    ca = 1-alpha
    return [
        (-h,0),
        (0,-lam),
        (common + t,0),
        (common + t + ca*h,-lam*ca),
        (common + tau*(1-q) + h*(1-r-r*sig),-lam*(1-r)),
        (common + tau*ca + h*(1-beta*sig),-lam),
    ]

def hull(curves):
    """Active lines on [0,+infinity), in order of increasing slope.

    Starting at the previous change point, a later line enters the upper
    envelope where its excess over the last line becomes nonnegative.
    Remove fully covered intervals, including intervals shrunk to points.
    """
    out=[]
    for slope,offset in sorted(curves):
        while out:
            x,m,b=out[-1]
            if slope==m:
                out.pop()
                continue
            crossing=(b-offset)/(slope-m)
            if crossing>x:break
            out.pop()
        out.append((crossing if out else 0,slope,offset))
    return out

def head_total(env,heads):
    """Integrate affine pieces exactly between all genuine switches.
    Positive P falls at speed 2F. When P is zero the integrand vanishes.
    """
    ans=0
    for l,u,twoF in heads:
        for j,(start,slope,offset) in enumerate(env):
            if start>=u:break
            end=min(u,env[j+1][0]) if j+1<len(env) else u
            if end<=l:continue
            a=max(start,l)
            # interval in scale time times average of the endpoint values
            ans+=(end-a)*(slope*(end+a)+2*offset)/(2*twoF)
    return ans

def certified_heads(r,q,Q,sig,alpha,beta,lam,tau,heads):
    # Exact price computed from the six alternative expressions. Recompute
    # them separately from the floating-point proposal, by evaluating at
    # two P-values. Cut each line's domain against every other line.
    def alternatives(P):
        U=(1-tau)*P-lam
        J=Q*P
        B=max((1-q)*P,P-q*sig*P)
        return (tau*P, tau*P+U, J+tau*B, J+(1-alpha)*U+tau*B,
                J+(1-r)*U-(1-tau)*r*sig*P+tau*P*(1-q),
                J+U-(1-tau)*beta*sig*P+tau*P*(1-alpha))
    ab=set((v-u-1,u) for u,v in zip(alternatives(R(0)),alternatives(R(1))))
    left=min(l for l,u,t in heads)
    right=max(u for l,u,t in heads)
    total=R(0)
    covered=[R(0)]*len(heads)
    for a,b in ab:
        low,high=left,right
        for c,d in ab:
            if a==c:
                if b<d: low=high
            elif a<c:
                high=min(high,(d-b)/(a-c))
            else:
                low=max(low,(d-b)/(a-c))
            if low>=high:break
        if low>=high:continue
        for j,(l,u,speed) in enumerate(heads):
            start,stop=max(l,low),min(u,high)
            if start<stop:
                covered[j]+=stop-start
                total+=((a*start+b)+(a*stop+b))*(stop-start)/(2*speed)
    demand(all(end-start==w for w,(start,end,speed) in zip(covered,heads)),
           'incomplete trapezoid decomposition')
    return total

def guess(r,q,Q,sig,alpha,beta,D,rate,limit,delta,length,heads,allowance,l,H,cap):
    # The cap on tau splits the interval into two convex pieces.
    # Search heuristically, then check the returned point exactly.
    p=1-r*(1+1/l)
    def deduct(x,t):
        mass=(1-t)*delta
        return length*min(x, p*x+(1-p)*mass, mass+cap, mass+(1-t)*p*l*H)
    def val(x):
        t=min(x/rate,limit)
        env=hull(lines(r,q,Q,sig,alpha,beta,x,t))
        bill=x*D+head_total(env,heads)-deduct(x,t)
        if allowance is not None:
            env=hull(lines(r,q,Q,sig,alpha,beta,x,0.))
            alt=x*D+head_total(env,heads)-deduct(x,0)
            bill=max(bill,alt-allowance)
        return bill
    pivot=min(3.,rate*limit)
    best=min((val(x),x) for x in (0.,pivot,3.))
    golden=0.6180339887498949
    for a,b in ((0.,pivot),(pivot,3.)):
        if a>=b:continue
        c=b-golden*(b-a)
        e=a+golden*(b-a)
        zc,ze=val(c),val(e)
        for _ in range(21):
            if zc<ze:
                b,e,ze=e,c,zc
                c=b-golden*(b-a)
                zc=val(c)
            else:
                a,c,zc=c,e,ze
                e=a+golden*(b-a)
                ze=val(e)
        best=min(best,(zc,c),(ze,e))
    return R(round(best[1]*2**32),2**32)

def check_price(r,gamma,S,upper,f,g,k,Q,delta,K0=None,fee=0,b1=R(1,4),H=1,cap=0,chi=0):
    """Verify the entire closed low-slope interval or fail with an exception."""
    r,gamma,S,upper,f,g,k,Q,delta=map(R,(r,gamma,S,upper,f,g,k,Q,delta))
    q=r/(1-r)
    sig=Q/k
    b1=R(b1)
    b2=R(1,2)-b1
    demand(0<2*r<1 and 0<2*gamma<1 and S>0 and q<=upper<=1/q
           and f>0 and g>0 and q<k<1 and 0<sig<=1 and
           b1>0 and b2>0 and delta==max(0,R(1,2)-b1*f-b2*g),'price parameters')
    H,cap=R(H),R(cap)
    demand(0<=cap<=H<=1,'rebate parameters')
    Kmax=(b1*f+b2*g)/q+S*upper+chi
    K=Kmax if K0 is None else R(K0)
    fee=R(fee)
    demand(K>0 and fee>=0,'price threshold and fee')
    # For K_s>K use a convex combination of this weight and zero.
    # Both bills must use exactly the same lambda.
    allowance=K*fee if K<Kmax else None
    allow64=None if allowance is None else float(allowance)
    length=R(1,2)-gamma
    heads=tuple((max(0,A-2*width*F),A,2*F) for A,F,width in
                ((f,f,b1),((1-b1)*g-b1*f,g,b2)) if A>0)
    heads64=[tuple(map(float,v)) for v in heads]
    stack=[(q,k/r-1,0)]
    count=0
    while stack:
        l,u,depth=stack.pop()
        alpha=r*(1+1/u)
        beta=r*(1+l)
        D=1-alpha-gamma*r
        rate=u*K
        limit=min(R(1),sig/max(1/(l*l)+1/l,r*(1+1/l)/q))
        lam=guess(*map(float,(r,q,Q,sig,alpha,beta,D,rate,limit,delta,length)),heads64,allow64,float(l),float(H),float(cap))
        tau=min(lam/rate,limit)
        demand(0<=tau<=1 and 0<=lam<=3 and lam>=tau*u*K and
               tau*max(1/l**2+1/l,r*(1+1/l)/q)<=sig and sig*u<=1,'invalid proposed pair')
        def debit(weight):
            paid=(1-weight)*delta
            p=1-r*(1+1/l)
            deduction=min(lam,p*lam+(1-p)*paid,paid+cap,paid+p*l*(1-weight)*H)
            return length*deduction
        amount=certified_heads(r,q,Q,sig,alpha,beta,lam,tau,heads)
        bill=D*lam+amount-debit(tau)
        demand(type(bill) is R,'inexact price')
        if allowance is not None:
            zero=certified_heads(r,q,Q,sig,alpha,beta,lam,R(0),heads)
            bill0=D*lam+zero-debit(R(0))
            demand(type(bill0) is R,'inexact zero-weight price')
            bill=max(bill,bill0-allowance)
        if bill<=0:
            count+=1
        else:
            demand(depth<31,('price could not be certified',l,u,bill))
            m=(l+u)/2
            stack.extend(((l,m,depth+1),(m,u,depth+1)))
    return count
