import forecast
"""Exact finite checks for the three row tests. No third party packages."""
from fractions import Fraction as R
from itertools import product
from functools import lru_cache

from pathlib import Path
from sys import argv
from newprice import check_price,verify_fold
from lowprice import low_price
from joint import common,split_prediction
from os import getenv
# Optional distribution of whole rows. With no environment both run the entire proof.
rank=int(getenv('CERT_RANK',0))
workers=int(getenv('CERT_WORKERS',1))
if not 0<=rank<workers:raise ValueError('index')

LAM, CO, EPS, TOP, SPL, ON = (R(getenv(label, default)) for label,default in
            zip(('LAM','CO','EPS','TOP','SPL','ON'),('.158','.76','.009','.0067','.35','.065')))
KC, TRIM, PARTS = R(getenv('KC','.38')), R('.0001'), 128
ET, NEGW = R(getenv('ET','.053')), R(1,10**12)
FIRST, LAST, RIGHT_EDGE, LEFT_EDGE = (int(getenv(label,default)) for label,default in
            zip(('FIRST','LAST','RIGHT_EDGE','LEFT_EDGE'),(48,73,52,60)))

# Adapted from the private 0.193 verifier. The data file contains
# upper f g k p rho nu omega Q K0 C Vactual b1 ratio share extra k2 Q2, all rational.
if len(argv)!=16:
    raise SystemExit('Usage: python3 certify.py bands.txt r gamma Vlo Vmid Vhi sigma0 xi1 xi2 guard H D Y0 Y1 E1')
DATA = [tuple(map(R,s.split())) for s in
        Path(argv[1]).read_text().splitlines() if s.strip() and not s.lstrip().startswith('#')]
r,gamma,vlo,vmed,vhi,sigma0,xi1,xi2,guard=map(R,argv[2:11])
H,D,Y0,Y1,E1=map(R,argv[11:16])
h=xi2+guard
q, m, d = r/(1-r), 1-gamma, r*(1+gamma)
L, S = 1/q, 1/(4*gamma)-R(1,2)
vmid2=R('.045')
MID = tuple(map(R,('.201','.73','.009','.00361','.356','.023','.417')))
HIGH = (LAM,CO,EPS,TOP,SPL,ON,KC)
DLOW=tuple(map(R,('.17','.32','.005','.00165','.38','.015','.55')))
def profile(v):
    if v==vmed:return DLOW
    return MID if v==vmid2 else HIGH
xi3=R('.62999')
T,Rt,Xc=map(R,('1.38','.059','.97'))
def reference(v):
    return R('.515') if v==vmed else R('.66') if v==vmid2 else R('.48') if v==vlo else sigma0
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
def cost(v,t,tilt=R(0)):
    """Return a lower and an upper bound on max (1-r)e [(1+t)theta(e)-t]/r by a rational tangent."""
    check(t>=0,'cost argument')
    lo,hi=R(0),v
    for _ in range(22):
        e=(lo+hi)/2
        n=numerator(v,e)
        dn=min(0,v-r*q-2*e)
        coef=(1+t)/(reference(v)*r)
        value=coef*n*e/(q+e)-e*t+q*tilt*(e-v)
        slope=coef*(n*q/(q+e)**2+dn*e/(q+e))-t+q*tilt
        if slope>=0:
            lo=e
        else:
            hi=e
    bound=(1-r)/r*(value+slope*((hi if slope>=0 else lo)-e))
    return (1-r)/r*value, R(-((-bound)*10**12//1),10**12)

@lru_cache(None)
def liability(v,t):
    if v not in (vmed,vmid2,vhi):
        return cost(v,t)
    LAM,CO,EPS,TOP,SPL,ON,KC=profile(v)
    base, tilted = cost(v,t), cost(v,t,CO*LAM)
    return tuple(max(R(0),a-CO*TOP,b) for a,b in zip(base,tilted))

@lru_cache(None)
def validate_discount(v):
    LAM,CO,EPS,TOP,SPL,ON,KC=profile(v)
    sigma0=reference(v)
    onset=ON-TRIM
    join=v-TOP/LAM
    check(0<TOP<R('.01') and 0<join<v and CO>=0 and EPS>0 and
          0<SPL<=1 and KC>r and onset>0 and TRIM>=R(400,10**40),'discount parameters')
    check(liability(v,R(0))[1]+CO*TOP < R(1,4),'lag total')
    def theta(e): return numerator(v,e)/(sigma0*r*(q+e))
    BV=r*(q+v)/(r*q+v)
    check(onset*(BV-KC)>=TOP and onset*(1-KC-theta(0))>=TOP+cost(v,R(0))[1],
          'fast discount')
    check(SPL*theta(join)*(q+join)>=TOP and SPL*(q+join/r)>=sigma0*LAM,
          'discount on transposed branch')
    if v==vhi:
        ramp_floor=R('.033')
        check(ramp_floor<ON and 400*R(1,10**40)<=TRIM*ramp_floor/ON
              and ramp_floor*(onset*(1-KC-theta(0))-TOP)>=ON*cost(v,R(0))[1],
              'second ramp floor')
        # Bound the transposed intercept and loss of weight at once.
        bottom, floor = R('.35'), R('.77')
        check(r<bottom and q+v<bottom and r*KC/(KC-r)>=bottom and
              floor*r<=bottom-r,'transposed range')
        cases=[(R(1),bottom,KC)]   # high transposed slopes
        for j in range(33):
            lo=bottom+R(j,50)
            alpha=lo+R(1,50)
            x=r/(lo-r)
            for h0 in range(3):
                lost=R('.045')*h0
                mass=R('.865')/(R('.865')+lost+R('.045'))
                K=max(q,min(KC,r*(1+2*x-floor*x*x)-lo*lost))
                cases.append((mass,alpha,K))
        for mass,alpha,K in cases:
            check(0<K and K*(q+v/r)<mass*alpha,'price range')
            for flat in (True,False):
                for j in range(PARTS):
                    a,b=[join*i/PARTS if flat else join+(v-join)*i/PARTS for i in (j,j+1)]
                    G=1-theta(a)
                    E=(q+b)/(q+b/r)
                    switch=K*(1/G-(q+a)/alpha)/(mass*E-K*(q+b)/alpha)
                    check(0<switch<=1 and mass*G*E>=K,'price switch')
                    net=1-mass*switch
                    if flat:
                        check(theta(b)*(q+b)*net>=TOP,('price plateau',j))
                    else:
                        check((q+a/r)*net>=LAM*sigma0,('price ramp',j))
                    edge=(1-mass)*theta(b)*(q+b)+onset*(G*mass*E-K)
                    check(edge>=min(TOP,LAM*(v-a)),('price edge',j))
        return
    for j in range(PARTS):
        a,b=join*j/PARTS,join*(j+1)/PARTS
        z=q+b-KC*(q+b/r)/(1-theta(a))
        check(theta(b)*z>=TOP,('flat discount',j))
        a,b=(join+(v-join)*i/PARTS for i in (j,j+1))
        z=q+b-KC*(q+b/r)/(1-theta(a))
        check((q+a/r)*z>=LAM*sigma0*(q+b),('affine discount',j))

@lru_cache(None)
def negative_tangent(e):
    # p_e = e N(e)/(q sigma r (q+e)).  At ET the positive-part
    # square in N is zero.  The supporting line gives E0-p_e >= a-k*ell.
    check(0<e<=vhi and 2*e>=vhi-r*q,'negative tangent domain')
    n=numerator(vhi,e)
    v=e*n/(q*sigma0*r*(q+e))
    d=(q*n+e*(q+e)*(vhi-r*q-2*e))/(q*sigma0*r*(q+e)**2)
    E0=cost(vhi,R(0))[1]
    a=E0-v-d*(vhi-e)
    k=-d/LAM
    check(0<a<=min(E0,k*TOP) and a<R('.014') and NEGW>=R(400,10**40),'negative saving')
    return a,k

@lru_cache(None)
def suffix_hull():
    # Start on the zero line at TOP. Append active lines in order
    # of decreasing abscissa. Drop those erased by the new line.
    hull=[(TOP,R(0),R(0))]
    for a,k in sorted([negative_tangent(j) for j in (R('.052'),ET,R('.068'),vhi)],key=lambda v:v[1]):
        while True:
            right,A,K=hull[-1]
            check(k>K,'increasing slopes')
            left=(a-A)/(k-K)
            if left<right:break
            if len(hull)==1 and left==TOP:break
            hull.pop()
        hull.append((left,a,k))
    points=[(R(0),hull[-1][1])]
    points.extend((x,a-k*x) for x,a,k in reversed(hull) if 0<x<=TOP)
    lines=[negative_tangent(j) for j in (R('.052'),ET,R('.068'),vhi)]
    check(all(z==max(R(0),max(c-d*x for c,d in lines)) for x,z in points),'suffix lines')
    return points

def suffix_mass(x,t,s):
    # Difference of primitives over [x-2t,x], divided by two.
    return t-(sq(x)-sq(x-s)-sq(x-2*t)+sq(x-2*t-s))/(4*s)


def cap(z):
    return min(D,r*sq(z-Y0)/z,E1+r*sq(z-Y1)/z)

def certify(index, lower, last, guard_price):
    global offset0,offset1
    top,f,g,k,p,rho,cov,omega,Q,K0,C,v,b1,ratio,share,extra,k2,Q2,*additional=DATA[index]
    sigma0=reference(v)
    low=v in (vlo,vmed)
    kmax=k+ratio if low else k
    upper=top if top else L
    eta=numerator(v,0)/(sigma0*r*q)
    E0=cost(v,R(0))[1]
    BV=r*(q+v)/(r*q+v)
    b2=R(1,2)-b1
    check(0<b1<R(1,2) and b1*10**40%1==0,"fast mesh")
    raw=R(1,2)-b1*f-b2*g
    delta=pp(raw)
    intercept=p+(m-R(1,2))*delta
    check(v in (vlo,vmed,vmid2,vhi),'gain choice')
    check(0<eta<1 and sigma0*r**2>=(r*q+v)**2 and 4*E0<1,'bad branch')
    check(cov>=0,'covariance')
    check(0<f<=3 and 0<g<=3 and 0<=omega<=r*S,'weights')
    if last is None:
        check(v==vlo,'first gain')
    else:
        old_v,old_raw,old_intercept,old_omega,old_lower=last
        check(pp(-raw)>=pp(-old_raw),'negative tail coefficient')
        if v!=old_v:
            check((old_v,v) in [(vlo,vmed),(vmed,vmid2),(vmid2,vhi)] and guard_price is None,'gain order')
            trigger=xi1 if v==vmed else xi3 if v==vmid2 else xi2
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
    if index%workers!=rank:
        return upper,(v,raw,intercept,omega,lower),guard_price,0,0,0,R(-10)
    check(upper<=Y0 or omega==0,"localized monotonicity")
    check(lower<upper<=L and q<k<=kmax<=BV and kmax<1-eta,'band')
    discounted = v in (vmed,vmid2,vhi)
    LAM,CO,EPS,TOP,SPL,ON,KC=profile(v)
    if discounted:
        validate_discount(v)
        if v==vhi:
            check(Q>q+R('.042'),'high price eligibility')
            check(R('.77')<=Q/k<=Q2/k2<=1,'high price slope floor')
            points=suffix_hull()
            short=E0/(1-k2-eta)
            check(0<short<R('.033') and E0*g<R('.03'),'signed suffix bounds')
        check(kmax<=KC and min(f,g)>=R('.1') and C+EPS<r,'discount range')
        Hmax=min(R(1),2*b1/SPL)
        Hmass=b1-SPL*(2*Hmax-Hmax**2)/4
        Hvar=b1-SPL*(Hmax-Hmax**3/3)/2-Hmass**2/b1
    Epay=liability(v,R(0))[1]
    if raw>=0:
        penalty=S*Epay
    else:
        check(v==vhi and lower>h and guard_price is not None,'negative tail band')
        verify_fold(r,v,sigma0,LAM,CO,TOP)
        budget=(lower-h)*(r*(lower-h)-(intercept+omega*lower-guard_price)/S)/lower
        reserve=(lower-Y0)*(r*(lower-Y0)-(intercept+omega*lower-offset0)/S)/lower
        reserve1=(lower-Y1)*(r*(lower-Y1)-(intercept+omega*lower-offset1)/S)/lower
        # u=1/w. Retain this weight also on the cap term.
        def point(j):return 4*gamma**2+j*(1-4*gamma**2)/32
        for j in range(32):
            u0,u1=point(j),point(j+1)
            weight=R(2,5)+R(3,5)*S*u0/(m-R(1,2))
            loss=Epay-liability(v,-raw*u1)[0]
            check(weight*budget>=loss,'high label guard')
            check(weight*reserve>=u1*cap(upper)+loss,'first threshold')
            check(weight*reserve1>=u1*pp(cap(upper)-E1)+loss,'second threshold')
        penalty=R(0)
        for j0 in range(1,129):
            t=-raw/(1+2*j0*S/128)**2
            penalty+=S/128*liability(v,t)[1]
    check(0<Q<=q+v*min(1,Q/(k*sigma0)),'gain')
    check(Q*eta*L<=k,'history')
    check(K0>0 and C>=0,'surcharge')
    a=(1-b1)*g-b1*f
    check(0<=a<=g,'late slope')
    check(C<r,"variance")
    check(omega==0 and (v!=vlo or E0<=R('.0005')),'security response cap')
    chi=R(0)
    step=R(0)
    if v==vlo:
        for cutoff in map(R,('.29','.33','.37','.41','.435','.445')):
            check(upper<=cutoff or lower>=cutoff,'security cut')
        chi=next((R('.02')/2**n for n,t in enumerate(('.29','.33','.37','.41','.435','.445')) if upper<=R(t)),R(0))
        if upper>R('.37'):
            step=R('.000009') if upper<=R('.41') else R('.000042') if upper<=R('.435') else R('.000028') if upper<=R('.445') else R(0)
        check((m-R('.5'))*chi<=gamma*q*(b1*f+b2*g+S),'anchor')
    else:
        check(lower>=R('.44998'),'security region')
    check(q<k2 and (low or k2<=k) and 0<Q2<=q+v*min(1,Q2/(k2*sigma0)) and Q2*eta*L<=k2,"second response")
    check(len(additional)==(2 if low else 0),"asymmetric rows")
    if low:
        ratio2,share2=additional
        check(k2<k2+ratio2<=BV and k2+ratio2<1-eta,"second pair")
    if v==vmed: check(chi==0 and raw>=0,'second gain geometry')
    if v==vhi:
        cut=R('.051')
        deriv=(q*numerator(v,cut)+cut*(q+cut)*min(0,v-r*q-2*cut))/(q*sigma0*r*(q+cut)**2)
        check(vmid2<=cut<=v and deriv+CO*LAM<=0,'gain cutoff')
    heads=((f,f,b1,r-C-(EPS if discounted else R(0))),(g,a,b2,r+cov/(b2*g)))
    nprices=(low_price if low else check_price)(r,gamma,S,upper,f,g,k,Q,delta,K0,C,H*cap(lower)/D,cap(lower),b1,chi,ratio,share,extra,*((k2,Q2,ratio2,share2) if low else (k2,Q2,R(".051"),lower)))

    menus=[(K0,share*K0)]
    if v==vhi and sum(row[11]==vhi for row in DATA[:index])<18:
        dk,dm=(R('.188'),R('.09')) if index<63 else (R('.18'),R('.055'))
        altK=K0-dk
        altM=share*K0-dm
        check(0<=altM<=altK and altK>0,"alternative price domain")
        nprices+=check_price(r,gamma,S,upper,f,g,k,Q,delta,altK,C,H*cap(lower)/D,cap(lower),b1,chi,ratio,altM/altK,extra,k2,Q2,R(".051"),lower)
        menus.append((altK,altM))

    def supremum(a,b,Q,rate,width,B):
        V=Q**2*width**3/rate
        J0=Q*chord(a,b)*4*width
        bound=J0+V*(4-3*width/B)/48
        C=Q*width*abs(a-b)/2
        J=V/4
        if width==B and a*b<0 and C>J:
            t=max(a,b)/abs(a-b)
            bound-=J*t*t*(1-t)**2*pp(1-J*(1-2*t)**2/(C-J/2))
        return bound

    prefix_power=0
    if v==vhi:
        check(6*eta*Q/k<=1 and 3*(q+v/r)<=2 and (Q/k+2*SPL/3)*eta<=q,
              'two-sided switch slopes')
        check(400*R(1,10**40)<=R(1,10**12),'transfer width')
        dur=min(b1/2,SPL/2)
        amp=dur*(b1-dur)/b1
        tailmass=Hmass-dur**2/SPL
        hm=tailmass/(b1-dur)
        scatter=Hvar+Hmass**2/b1-4*dur**3/(3*SPL**2)-tailmass*hm
        check(0<=hm<=1 and scatter>=0 and EPS>TOP*R(3,2)*amp/SPL,'prefix variance')
        prefix_power=3*f*TOP*dur*b1/SPL
        # Integrate the price-dependent affine part exactly up to a.
        slopes=[]
        sign=Q/k
        kd=R('1.5')/SPL
        nu=1/SPL+kd*sign
        for a in map(R,('.04','.065','.09','.12','.15','.175')):
            if a>=b1 or 2*a>=SPL:continue
            j=Hmass-a*a/SPL
            mean=j/(b1-a)
            Dv=a*(1-a/b1)
            vc=Hvar+Hmass**2/b1-4*a**3/(3*SPL**2)-j*mean+nu**2*a**3/3
            budget=EPS-TOP*kd*Dv
            check(vc>=0 and budget>0 and a*(b1-a)<=dur*b1,'integrated prefix')
            ceiling=sign+(1-2*pp(nu-kd*q)*a)/kd
            slopes.append((a,kd*a,nu*a,ceiling,mean,Dv,vc,TOP/(4*budget)))

    @lru_cache(None)
    def scalar(u,w,y,k=k,Q=Q,share=share,kmax=kmax):
        x=2*(b1*u+b2*w)
        total=((m-R(1,2))*delta+penalty-S*(d+r*y))*y
        def tri(U):
            aa=1+q*x
            bb=aa+(min(x,Xc)-q)*(1/T-q)
            return (sq(U)-sq(U-2*bb*Rt))/(4*bb)+sq(U-2*aa*Rt)/(4*aa)
        total+=(Xc-q)*(Rt/T)**2*pp(x-T)
        total+=tri(S*y-x/2)-(p+omega*y)*(x-y)-(rho-cov*(w-y))*(u-w)
        if upper>Y0:
            total+=(D/H)*(tri(S*y-x/2+(D if upper>Y1 else E1)*H/D)-tri(S*y-x/2))
        M=g*b2*w+S*y+chi
        add=R(0) if low else pp(share*K0-M)
        charges=[]
        for price,offset in menus:
            deficit=R(0) if low else pp(offset-M)
            charges.append(u*(C*pp(f*b1*u+M+deficit-price)+extra*deficit))
        total+=step+chi*((1-r)*(y-q)+R('.0005')-x/2-R('.20')*y)
        starts=((f*b1*u+g*b2*w+S*y+chi)/f,b2*w-b1*u+(S*y+chi)/g)
        option0=option1=R(0)
        discount_bounds=[]
        if discounted:
            discarded=pp(b1*u-(starts[0]-ON)/2)
            kept=min(b2*w,(starts[1]-ON)/2)
            if v==vhi:
                ramp_floor=R('.033')
                bal=2*b2*w-starts[1]
                kept=b2*w-(2*ramp_floor*pp(bal+ramp_floor)+sq(bal+ON)-sq(bal+ramp_floor))/(4*ON)
            c1=f*(Hmass*u-Hmax*discarded-TOP*Hvar/(4*EPS))
            c2=R(0) if v==vmed else min(g,(g-heads[1][1])/SPL)*kept
            Z=CO*S*y-c1-c2
            if v==vhi:
                n=g*suffix_mass(starts[1],b2*w,short)
                check(n>=0,'integrated suffix')
                def signed(z):return max(z*l-n*m for l,m in points)
            option0=TOP*pp(Z)
            option1=signed(Z) if v==vhi else option0
            if v==vhi:
                for h1 in (2,4,6,R(-3,2)):
                    C0=min(1,(h1*(Q/k-starts[0])-abs(h1)*R(1,10**12)
                              +min(0,2*dur*(1+h1*(u-Q/k))))/SPL)
                    varc=scatter+amp*((1-hm)**2+sq(hm-C0))
                    varc=3*varc+R(3,2)*(2*h1/SPL*dur*u)**2*(dur/2-dur**2/(3*b1))
                    eps=EPS-TOP*max(0,-h1)*amp/SPL
                    z1=CO*S*y-c2-f*((tailmass+dur*C0)*u-discarded-TOP*varc/(4*eps))
                    discount_bounds.extend((TOP*pp(z1),signed(z1)))
                for a,ka,na,ceiling,avg,dv,vc,mult in slopes:
                    O=min(ceiling,starts[0])-R(1,10**12)
                    gap1=avg-na+kd*(sign+2*a*u)
                    bound=vc+dv*max(R(0),kd*ceiling-gap1,gap1-kd*O)**2
                    z1=CO*S*y-c2-f*(u*(Hmass+ka*(O-sign+(sign-u)*a))-discarded-mult*bound)
                    discount_bounds.append(signed(z1))
        z=1-kmax-eta
        gap=E0/z
        for head,((F,A,B,rate),mu,o) in enumerate(zip(heads,(u,w),starts)):
            if head:
                k,Q=k2,Q2
                if low: share,kmax=share2,k2+ratio2
                z=1-(kmax if low else k)-eta
                gap=E0/z
            e=o-2*B*mu
            if low:
                s=Q/k
                w=(Q-kmax*share)/(s-share)
                total+=mu*((sq(A)-sq(A-2*B*F))/(4*F)-F*(d+r*mu)*B)
                total+=F/4*(eta*(sq(o)-sq(e))+z*(sq(o-gap)-sq(e-gap)+4*B*gap*mu))
                for sig,weight in ((s,w),(share,kmax-w)):
                    a=o-sig*A/F
                    b=e-sig*(A-2*B*F)/F
                    total+=F*weight*(sq(a)-sq(b))/4
                    if head or mode is None:
                        total+=F*sig*weight/Q*supremum(a,b,Q,rate,B,B)
                if head==0 and mode is not None:
                    total+=F*common(mode,o,e,B,Q,rate,k,share,kmax)
                continue
            a=o-Q*A/(k*F)
            b=e-Q*pp(A-2*B*F)/(k*F)
            total+=mu*((sq(A)-sq(A-2*B*F))/(4*F)-F*(d+r*mu)*B)
            total+=F/4*(eta*(sq(o)-sq(e))+z*(sq(o-gap)-sq(e-gap)+4*B*gap*mu)
                        +k*(sq(a)-sq(b)))
            if isinstance(mode,tuple) and head==0:
                total+=F*common(mode,o,e,B,Q,rate,k,R(0),k)
            elif mode is None or head!=0:
                width=min(B,A/(2*F))
                bch=a-2*width*(mu-Q/k)
                if head and forecast.setting(index+1):
                    total+=F*forecast.later(a,bch,B,width,Q,rate,w,forecast.setting(index+1))
                else:
                    total+=F*supremum(a,bch,Q,rate,width,B)
            else:
                t=abs(mode)
                if mode<0: a,b=b,a
                mid=a+t*(b-a)
                def bump(x):
                    return Q*B*B*(x-x*x/2)**2/(2*rate)
                U,VV=bump(t),bump(1-t)
                old=Q*B*(t*(U+4*chord(a-U,mid-U))+(1-t)*4*chord(mid+VV,b+VV))
                total+=F*min(old,forecast.prefix(a,b,t,Q,rate,B))
        return tuple(total+option+charge for charge in charges for option in [option0,option1]+discount_bounds)

    curv=(prefix_power+2*r*f*b1+(f+g)*b1**2/2,2*r*g*b2+(g*g/f+g)*b2**2/2+2*cov,2*r*S+S*S*(1/f+1/g)/2)
    def boxes(box,dep=0):
        vals=[c*(hi-lo)**2 for (lo,hi),c in zip(box,curv)]
        # Each option is valid throughout the box.  Use a single option
        # for all eight corners, then take the better interpolation bound.
        mx=min(max(column) for column in zip(*(scalar(*point) for point in product(*box))))
        if mx+sum(vals)/8 <= -margin:
            return 1,dep,mx+sum(vals)/8
        check(dep<55 and all(min(scalar(*point))<=-margin for point in product(*box)),('box unresolved',index+1,box,mx))
        i=vals.index(max(vals))
        lo,hi=box[i]
        mid=(lo+hi)/2
        n,depth,uppers=zip(*(boxes(box[:i]+(half,)+box[i+1:],dep+1)
                      for half in ((lo,mid),(mid,hi))))
        return sum(n),max(depth),max(uppers)
    pieces=forecast.modes(index+1,q,L)
    if low or 40<=index+1<=64: # Select bands here
        pieces=split_prediction(q,L,lower,upper,f,g,b1,S,chi,k,Q,heads[0][3],kmax,
                                share if low else R(0),M=8 if low else 4,alpha=R(1) if low else R('.35'))
    tests=[]
    for left,right,mode in forecast.refine(index+1,pieces):
        scalar.cache_clear()
        tests.append(boxes(((q,L),(left,right),(lower,upper))))
    count=sum(t[0] for t in tests)
    depth=max(t[1] for t in tests)
    ub=max(t[2] for t in tests)
    scalar.cache_clear()
    print(index+1,nprices,count,depth,-((-ub)*10**9//1),flush=True)
    return upper,(v,raw,intercept,omega,lower),guard_price,nprices,count,depth,ub

if __name__=='__main__':
    check(q<=Xc<=L and q<=T<=L and 0<Rt<=T*S,'tail time')
    check(0<2*r<1 and L<5 and R(1,4)<=gamma<R(1,2),'base')
    check(1/(4*gamma**2)<=4 and 1/(2*gamma**3)<=32,'tail bounds')
    K,B=m*10**40,2**62
    check(K.denominator==1 and R(1,4)%(m/K)==0 and K>=10**38,'mesh')
    check(0<vlo<vmed<vmid2<vhi<q and 0<guard and q<xi1-guard<xi1+guard<xi3-guard<xi3+guard<xi2-guard<h<L,'trigger')
    hmesh=m/K
    D0=R(15,B)+R(10,10**19)
    error=500*D0+R(5000,B)+8000*hmesh+2000*(R(2,B)+4*(D0+10*hmesh)/(S*guard))
    check(error<R(8,10**9)<margin and hmesh==R(1,10**40) and DATA,'errors')
    check(q<Y0<Y1<h and 0<E1<=D<=H<=1,"localized cap")
    check((xi1,guard,Y0,Y1)==tuple(map(R,('.44999','.00001','.45','.68'))),'security parameters')
    T0=m-R('.5')
    # Exact security leakage charged to the smaller y in each pair.
    rates=tuple(map(R,('.02','.01','.005','.0025','.00125','.000625','0')))
    edges=tuple(map(R,('.29','.33','.37','.41','.435','.445')))+(L,)
    costs=tuple(map(R,('0','0','0','.000009','.000042','.000028','0')))
    for i,chi in enumerate(rates):
        for j in range(i+1,len(rates)):
            dx=edges[j-1]-edges[i]
            fee=r*pp(chi-rates[j]/(2*T0))-(chi-rates[j])*dx*(R('.8')-r)*S/(T0*T0)
            check(T0*fee<=costs[i],'step costs')
    shift=R(".02525")
    check(D<=H and 3*q+H<=1 and 2*shift*(1+shift)<=q**2,'shift')
    print('Middle discount',*MID)
    print('Negative tangent, kappa cap',ET,KC)
    print("Discount LAM CO EPS TOP SPL ON",LAM,CO,EPS,TOP,SPL,ON,"bands",FIRST,LAST,RIGHT_EDGE,LEFT_EDGE)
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
    print('PASS' if workers==1 else 'SHARD',r,N,M,depth_max,'max upper in billionths rounded up',-((-upper)*10**9//1))
