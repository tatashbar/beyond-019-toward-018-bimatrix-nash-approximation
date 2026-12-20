"""Independent three-weight price verifier, adapted from the 0.18825 note.

Heuristic proposals use floats. An accepting leaf is always checked over
the rationals. The two weights can differ only by the permitted ratio.
"""
from fractions import Fraction as R
from bisect import bisect_left
from itertools import accumulate

def demand(test, msg):
    if not test:
        raise ArithmeticError(msg)

def check_fold(label,r):
    # Differentiate e*(V-e)*(rq+e)/(q+e) as a quotient of polynomials.
    V=label.v
    den=label.sigma*r
    rate,discount,_,peak,_,_,_=label.terms
    q=r/(1-r)
    def evalp(x,s):
        demand(0<x<=V and x*2>=V-r*q,"tail anchor outside quadratic piece")
        b=V*r*q
        a=V-r*q
        g=x*(b+x*(a-x))
        dg=b+x*(2*a-3*x)
        frac=g/(x+q)
        slope=(dg-frac)/(x+q)
        return ((1+s)*frac/den-x*s)/q,((1+s)*slope/den-s)/q
    x=R(51,1000)
    f,d=evalp(x,R(0))
    demand(d<=-rate*discount and x-q*f<=R(211,1000)*q,"fold slope")
    for site,allow,change in [(R(3327,100000),peak,R(0)),(R(4249,100000),rate*V,rate)]:
        v,h=evalp(site,R(11,250))
        # Upper tangent at site is below an affine discount on [0,V].
        demand(v-site*h+max(0,(h+change*discount)*V)<=allow*discount,"fold zero")


def lines(r,q,Q,sig,T,beta,lam,tau,h):
    m=1-tau
    c=1-q*sig
    x=Q-1
    values=[(-m,-h),(0.,-lam-h),(x+tau*c,-h*c),
            (x+tau*c+T*m,-T*lam-h*c),
            (x+tau*(1-q)+m*(1-r-r*sig),-(1-r)*lam-(1-q)*h),
            (x+tau*T+m*(1-beta*sig),-lam-T*h)]
    if h>0:
        values.extend([(-1.,0.),(-tau,-lam),(x,0.),(x+m*T,-T*lam),
                       (x+m*(1-r-r*sig),-(1-r)*lam),(x+m*(1-beta*sig),-lam)])
    return values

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

def certified_heads(r,q,Q,sig,T,beta,lam,tau,h,heads):
    # Compute all six or twelve exact affine expressions by evaluating
    # each at P=0,1. Use both branches of [tau*P-h]+ when h is positive.
    # The coefficient T multiplies the positive part, never a signed
    # correction alone. The terms containing T*U are paired with a
    # matching term omitting T*U.
    def alternatives(P):
        U=(1-tau)*P-lam
        J=Q*P
        for v in ((tau*P-h,R(0)) if h else (tau*P,)):
            B=max(1-q,1-q*sig)*v
            yield v
            yield v+U
            yield J+B
            yield J+B+T*U
            yield J+(1-r)*U-(1-tau)*r*sig*P+(1-q)*v
            yield J+U-(1-tau)*beta*sig*P+T*v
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

SLICES=256

def tail_grid(q,length,tilt):
    """Use left endpoints in local unweighted time for the nondecreasing shift."""
    def phi(u):
        s=u/(1-2*u)
        b=min(s,R(101,4000))
        legacy=4*q*s*s+2*(1/q-q)*b*(2*s-b)
        limit=q*q/2-s*(1+s)
        change=min(s,max(0,limit))
        stronger=2*q*s*(2+2*s-(1+q*q)/(1+2*s))-2*(1/q-q)*change*(2*limit-change)
        return 2*tilt*s+max(legacy,stronger)
    vals=tuple(phi(length*j/SLICES) for j in range(SLICES))
    demand(vals[0]==0 and all(x<=y for x,y in zip(vals,vals[1:])), 'tail ordering')
    return vals

def float_profile(grid):
    values=tuple(map(float,grid))
    return values,tuple(accumulate(values,initial=0.))

def certified_debit(lam,tau,delta,T,z,length,H,cap,grid,h=0,aneg=0,c0=1,peak=None):
    """Compute the rational lower sum including the original minimum."""
    m=1-tau
    t0=m*delta
    base=min(lam,t0)
    top=T*max(0,lam-t0)
    coeff=T*m*z
    fixed=min(cap,coeff*H)
    if h>0 and aneg>0:
        demand(delta==0,'negative tail case only')
        shift=min(c0,T)
        end=min(h,aneg*m)
        total=R(0)
        for j in range(1,9):
            right=length*j/8
            floor=min(h,m*max(0,aneg-R(11,250)/(1-2*right)**2))
            def raw(w):
                rate=m*z*w
                return shift*min(lam+floor,rate)+(T-shift)*min(lam+end,rate)
            for v in grid[32*(j-1):32*j]:
                total+=min(raw(v)+cap,raw(v+H))
        return length*total/SLICES
    if top<=fixed or coeff==0 or grid[-1]==0:
        return length*(base+min(top,fixed))
    # Sum the clipped ordinates directly. No approximate search enters here.
    extra=sum(min(top,coeff*value+fixed) for value in grid)
    return length*(base+extra/SLICES)

def _search(r,q,Q,sig,D,p,T,beta,l,u,delta,length,H,cap,profile,heads,
            allowance,ratio,scale,limit,minP,Mmax,M,b1,bf,Q2,sig2,aneg,c0,e2=0.,Ftot=0.,low=0.,high=0.):
    # This search has no authority to accept a candidate.
    levels,prefix=profile
    def deduct(x,t,h=0.,peak=0.):
        m=1-t
        mass=m*delta
        base=min(x,mass)
        u=max(0.,x-mass)
        factor=m*p*l
        fixed=min(cap,factor*H)
        def clipped(a,b,v,lo=0,hi=SLICES):
            if b<=v or a<=0 or levels[-1]==0.:
                return min(b,v)
            cut=bisect_left(levels,(b-v)/a,lo,hi)
            return ((prefix[cut]-prefix[lo])*a+(cut-lo)*v+(hi-cut)*b)/(hi-lo)
        if h<=0 or aneg<=0:
            return length*(base+clipped(factor,p*u,fixed))
        y=min(c0,p)
        last=m*(p-y)*l
        post=min(cap,last*H)
        end=u+min(h,aneg*m)
        total=0.
        for j in range(1,9):
            start=u+min(h,m*max(0.,aneg-.044/(1-length*j/4)**2))
            ceiling=y*start+(p-y)*end
            lo,hi=32*j-32,32*j
            if (y*start+post-fixed)*p>=(ceiling-fixed)*y or start==end or y==p:
                total+=clipped(factor,ceiling,fixed,lo,hi)
            else:
                total+=clipped(factor-last,y*start,fixed-post,lo,hi)+clipped(last,(p-y)*end,post,lo,hi)
        return length*total/8
    def val(x):
        t=min(x/scale,limit)
        if ratio or e2:
            t=min(t,max(0.,(minP-x)/(minP+u*(ratio*Mmax+e2*high))))
        peak=t*(1-ratio-e2)
        def cost(v):
            wt=v*t
            d=ratio*wt
            s=e2*wt
            ht=d*bf+s*Ftot
            base=b1*d*M+s*(b1*low+(.5-b1)*high)
            first=hull(lines(r,q,Q,sig,T,beta,x+(d*M+s*low)*l,wt,0.))
            second=hull(lines(r,q,Q2,sig2,T,beta,x-d*bf+s*low*l,wt-d,d*bf))
            return x*D+u*T*base+head_total(first,heads[:1])+head_total(second,heads[1:])-deduct(x-ht,wt-d-s,ht,peak)
        bill=cost(1.)
        if allowance is not None:
            other=cost(0.)-allowance
            if other>0:
                if allowance<=0:return max(bill,other)
                return min(bill+other**2/(4*allowance),max(bill,other-allowance,cost(.8)-.2*allowance))
        return bill
    right=min(3.,minP) if ratio or e2 else 3.
    pivot=min(right,scale*limit)
    if ratio or e2:
        pivot=min(pivot,minP*scale/(scale+minP+u*(ratio*Mmax+e2*high)))
    best=min((val(x),x) for x in (0.,pivot,right))
    golden=0.6180339887498949
    for a,b in ((0.,pivot),(pivot,right)):
        if a>=b:continue
        c=b-golden*(b-a)
        e=a+golden*(b-a)
        zc,ze=val(c),val(e)
        for _ in range(22):
            if zc<ze:
                b,e,ze=e,c,zc
                c=b-golden*(b-a)
                zc=val(c)
            else:
                a,c,zc=c,e,ze
                e=a+golden*(b-a)
                ze=val(e)
        best=min(best,(zc,c),(ze,e))
    return best[0],R(round(best[1]*2**32),2**32)

def check_price(r,gamma,S,upper,f,g,k,Q,delta,K0,fee,b1,H,cap,chi,ratio,share,extra,k2=None,Q2=None,Vmax=None,lower=None):
    """Certify all closed low slope intervals, or raise an exception."""
    tilt=0
    (r,gamma,S,upper,f,g,k,Q,delta,K,fee,b1,H,cap,chi,ratio,share,extra,tilt)=map(
        R,(r,gamma,S,upper,f,g,k,Q,delta,K0,fee,b1,H,cap,chi,ratio,share,extra,tilt))
    demand(0<2*r<1 and 0<2*gamma<1 and k>0,'base range')
    q=r/(1-r)
    sig=Q/k
    k2=R(k if k2 is None else k2)
    Q2=R(Q if Q2 is None else Q2)
    demand(0<k2<=k,'second interval')
    sig2=Q2/k2
    c0=R(1) if Vmax is None else R(Vmax)/q
    demand(sig<=sig2<=1 and sig2*(k/r-1)<=1 and c0>=0,'second slope and saving')
    length=R(1,2)-gamma
    b2=R(1,2)-b1
    A2=(1-b1)*g-b1*f
    demand(S==1/(4*gamma)-R(1,2) and 0<S<=R(1,2) and q<=upper<=1/q
           and f>0 and g>0 and q<k<1 and 0<sig<=1 and sig*(k/r-1)<=1
           and b1>0 and b2>0 and 0<=A2<=g and delta==max(0,R(1,2)-b1*f-b2*g),
           'price parameters')
    demand(0<=cap<=H<=1 and tilt>=0 and chi>=0,'rebate parameters')
    demand(0<=ratio<=1 and 0<=share<=1 and extra>=0 and (not ratio or chi==0),'split parameters')
    M=share*K
    Mmax=max(M,b2*g/q+S*upper+chi)
    Kmax=b1*f/q+Mmax
    demand(K>0 and K>ratio*M and fee>=0,'price threshold and fee')
    need_shift=R(101,4000)
    full=tail_grid(q,length,tilt)
    demand(2*need_shift*(1+need_shift)<=q*q and full[-1]<1,'shift feasibility')
    demand(3*q+H+tilt<=1,'shift ceiling')
    if chi>0:
        demand(H==cap==0 and length*sum(min(chi,v) for v in full)/SLICES>=chi/5, 'security shift')
    grid=tuple(max(R(0),v-chi) for v in full)
    profile=float_profile(grid)
    bf=b1*f
    minP=f*(1-2*b1)
    heads=((minP,f,2*f),(max(R(0),A2-2*b2*g),A2,2*g))
    heads64=[tuple(map(float,part)) for part in heads]
    aneg=max(R(0),b1*f+b2*g-R(1,2))
    if aneg>0:c0=R(211,1000) # check_fold is required by independent_sec.py
    ratios=[R(0)]
    if (ratio,share,extra)==(R('.45'),R('.425'),R('.009')):ratios.extend([R('.34'),R('.20')])
    if ratio:
        for j in (0,2,-2,4,-4,1,-1):
            candidate=ratio+R(j,20)
            if 0<candidate<=1 and candidate*share<1: ratios.append(candidate)
    options=[(x,R(0)) for x in ratios]
    if ratio and not aneg and upper>R('.823'):options.extend((R(j,100),R(0)) for j in (45,35,50,25,55,40,42,44,46,48,52,54,56,58,60,62,64,66,68,70,39,41,43,47,49,51,53,37,38,36))
    high=low=R(0)
    if lower is not None and aneg>0 and chi==0:
        high=S*upper
        low=S*R(lower)
        demand(0<=low<=high,'third weight band')
        extended=[]
        for e1 in [ratio,R(9,20),R(7,20),R(1,2),R(1,4),R(11,20)]:
            for e2 in [1-e1,R(2,5),R(1,5),R(1,10)]:
                if 0<e2<=1-e1 and (e1,e2) not in extended:
                    extended.append((e1,e2))
        options=options[:1]+extended[:4]+options[1:]+extended[4:]
        options.extend((R(j,100),R(0)) for j in (40,39,41,44,42,43,46,47,48,49,51,52,53,54))
    FT=bf+b2*g
    stack=[(q,k/r-1,0)]
    count=0
    while stack:
        l,u,depth=stack.pop()
        T0=1-r*(1+1/l)
        T1=1-r*(1+1/u)
        beta=r*(1+l)
        betahi=r*(1+u)
        D=T1-gamma*r
        limit=min(R(1),sig/max(1/(l*l)+1/l,r*(1+1/l)/q))
        demand(0<=T0<=T1 and sig*u<=1,'slope bounds')
        accepted=False
        for i,(rho,e2) in enumerate(options):
            if (aneg>0 or upper>R('.823')) and (depth<5 and i>=1 or depth<8 and i>=4 or depth<10 and i>=10):break
            budget=K-rho*M-e2*low
            if budget<=0:continue
            allowance=budget*fee if K<Kmax else None
            scale=max(u*budget,rho*bf+e2*FT)
            tmax=min(limit,extra/(rho*b1*betahi)) if rho else limit
            if 0<rho<1:tmax=min(tmax,R(27,200)/(1-rho))
            value,lam=_search(*map(float,(r,q,Q,sig,D,T0,T1,beta,l,u,delta,length,H,cap)),
                             profile,heads64,None if allowance is None else float(allowance),
                             *map(float,(rho,scale,tmax,minP,Mmax,M,b1,bf,Q2,sig2,aneg,c0,e2,FT,low,high)))
            # A skipped proposal can only force a finer cover or outright failure.
            if value>1.e-7 and depth<29:
                continue
            tau1=min(lam/scale,tmax)
            if rho or e2:
                if lam>minP:continue
                tau1=min(tau1,(minP-lam)/(minP+u*(rho*Mmax+e2*high)))
            tau2=tau1*(1-rho)
            tau3=tau2-e2*tau1
            demand(0<=rho<=1 and 0<=e2<=1-rho and 0<=tau3<=tau2<=tau1<=1
                   and 0<=lam<=3 and lam>=tau1*u*budget
                   and tau1*max(1/l**2+1/l,r*(1+1/l)/q)<=sig,'invalid proposed triple')
            demand((tau1-tau2)*bf+(tau2-tau3)*FT<=lam,'negative tail multiplier')
            if tau1>tau3:
                demand(lam+u*((tau1-tau2)*Mmax+(tau2-tau3)*high)<=(1-tau1)*minP
                    and b1*(tau1-tau2)*betahi<=extra,'split feasibility')
            demand(tau1==tau2 or tau2<=R(27,200),'second weight guard')
            def bounded(v):
                t1,t2,t3=v*tau1,v*tau2,v*tau3
                H2=(t1-t2)*bf
                H3=H2+(t2-t3)*FT
                D1=(t1-t2)*M+(t2-t3)*low
                D2=(t2-t3)*low
                first=certified_heads(r,q,Q,sig,T1,beta,lam+l*D1,t1,R(0),heads[:1])
                second=certified_heads(r,q,Q2,sig2,T1,beta,lam-H2+l*D2,t2,H2,heads[1:])
                debit=certified_debit(lam-H3,t3,delta,T0,l,length,H,cap,grid,H3,aneg,c0,tau3)
                bound=lam*D+u*T1*(b1*D1+b2*(t2-t3)*high)+first+second-debit
                demand(type(bound) is R,'inexact bill')
                return bound
            bill=bounded(R(1))
            if bill>0:continue
            if allowance is not None:
                bill0=bounded(R(0))
                if bill0>allowance and (bill0-allowance)**2> -4*allowance*bill:
                    if bill0>2*allowance or 5*bounded(R(4,5))>allowance:continue
            accepted=True
            if i and aneg>0:options.insert(0,options.pop(i))
            break
        if accepted:
            count+=1
        else:
            demand(depth<31,('price could not be certified',l,u))
            mid=(l+u)/2
            stack.extend(((l,mid,depth+1),(mid,u,depth+1)))
    return count
