"""Independent rational audit of scalar boxes in the 51-band certificate.

Usage: python3 -B audit_new.py path/to/bands.txt r gamma sigma0
The three parameters are exact decimal or fractional strings. The two
regimes start on rows 1 and 14 with overlap [0.77998,0.78]. The required
scalar margin is 10^-6.
No pricing, high-slope, or adaptive inequalities are assumed verified by
this script. CPython 3.12.16, standard library.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil
from sys import argv

if len(argv) != 5:
    raise SystemExit(__doc__)
r, gamma, sigma0 = map(F, argv[2:])
if not (0 < 2*r < 1 and 0 < 2*gamma < 1 and sigma0 > 0):
    raise ArithmeticError('invalid scalar parameters')
q, S = r/(1-r), 1/(4*gamma)-F(1,2)
L = 1/q

def p(v):
    return max(F(0),v)

def m2(x):
    return p(x)**2

@cache
def charge(v,t):
    # Concavity gives a global upper bound by evaluating a single tangent
    # at 0 and v. The search only chooses a useful tangent point.
    a,b = F(0),v
    for _ in range(40):
        u = (a+b)/2
        join = (v-r*q)/2
        num = (v+r*q)**2/4-m2(u-join)
        c = (1+t)/sigma0/r
        h = L*(c*u*num/(q+u)-t*u)
        g = L*(c*(q*num-2*p(u-join)*u*(q+u))/(q+u)**2-t)
        if g>0:
            a=u
        else:
            b=u
    top = max(h-g*u,h+g*(v-u))
    return F(ceil(top*10**10),10**10)

def checkband(lo,hi,f,g,k,pi,rho,nu,omega,Q,K,C,V):
    if not (q <= lo < hi <= L and min(f,g,Q,k,V) > 0 and min(nu,omega,C)>=0):
        raise ArithmeticError('invalid band')
    raw = (2-f-g)/4
    eta = (V*r*q+m2((V-r*q)/2))/(sigma0*r*q)
    E = charge(V,F(0))
    P = (F(1,2)-gamma)*p(raw)+S*sum(charge(V,p(-raw)/(1+S*F(i,12))**2)
                                      for i in range(1,25))/24
    a = 1-k-eta
    if not a>0:
        raise ArithmeticError('bad hinge coefficient')
    delta=E/a

    @cache
    def point(x1,x2,y):
        x=(x1+x2)/2
        Kreal=S*y+(f*x1+g*x2)/4
        b=L*C*p(Kreal-K)+(pi+omega*y)*(y-x)+(rho+nu*(y-x2))*(x2-x1)
        b+=m2(S*y-x/2)/(4+4*q*x)+y*P
        b-=r*((1+gamma)*Kreal+S*y*y+(f*x1**2+g*x2**2)/4)
        for w,mu,A,W,R in [(f,x1,f,Kreal,r),(g,x2,(3*g-f)/4,S*y+g*(x2-x1)/4,r+4*nu/g)]:
            b+=mu*(m2(A)-m2(A-w/2))/(4*w)
            B=W/w
            z=B-mu/2
            b+=w*(eta*(m2(B)-m2(z))+a*(m2(B-delta)-m2(z-delta))+E*mu)/4
            u=B-Q*A/(w*k)
            v=z-Q*(A-w/2)/(w*k)
            b+=w*k*(m2(u)-m2(v))/4
            if u<v:
                u,v=v,u
            C1=Q*(u-v)/8
            D=Q**2/(256*R)
            b+=w*D/12
            if u>0>v and C1>D:
                # Reflect the chord so it decreases. Once rearrangement
                # gives a prefix of relative length s, the remaining
                # objective is Q(su+(v-u)s^2/2)/4-D s^2(1-s)^2.
                # Its second derivative is at most -2C1+D<0. A tangent
                # minus (2C1-D)(s-s0)^2/2 is an upper bound everywhere.
                a0,a1=F(0),F(1)
                for _ in range(8):
                    s=(a0+a1)/2
                    derivative=Q*((1-s)*u+s*v)/4-2*D*s*(1-s)*(1-2*s)
                    if derivative>=0:
                        a0=s
                    else:
                        a1=s
                b+=w*(Q*(s*u+(v-u)*s*s/2)/4-D*s*s*(1-s)**2+derivative**2/(4*C1-2*D))
            elif v>=0:
                b+=w*Q*(u+v)/8
            elif u>0:
                b+=w*Q*u*u/(8*(u-v))
        return b

    # Inflate the stated curvature costs by 5%, 7% and 9%, respectively.
    curv=[(16*r*f+f+g)*F(105,3200),(16*r*g+g*g/f+g+64*nu)*F(107,3200),
          (4*r*S+S*S*(1/f+1/g))*F(109,200)]
    todo=[((q,L),(q,L),(lo,hi))]
    n=0
    peak=-1
    while todo:
        box=todo.pop()
        gaps=[curv[i]*(a-b)**2/8 for i,(a,b) in enumerate(box)]
        val=max(point(*corner) for corner in product(*box))
        if val>F(-1,10**6):
            raise ArithmeticError(('unresolved corner',box,val))
        val+=sum(gaps)
        if val<=F(-1,10**6):
            peak=max(peak,val)
            n+=1
        else:
            i=gaps.index(max(gaps))
            l,u=box[i]
            m=(l+u)/2
            todo.extend([box[:i]+(h,)+box[i+1:] for h in ((l,m),(m,u))])
    return n,peak

lo=q
n=0
peak=-1
j=0
with open(argv[1]) as file:
    for j,line in enumerate(file,1):
        hi,*params=map(F,line.split())
        if j==14:
            if lo!=F('.78'):
                raise ArithmeticError('missing transition')
            lo=F('.77998')
        hi=hi or L
        count,ub=checkband(lo,hi,*params)
        n+=count
        peak=max(peak,ub)
        lo=hi
        print(j,count,ceil(ub*10**9),flush=True)
if j!=51 or lo!=L:
    raise ArithmeticError('incomplete coverage')
print('PASS independent reconstructed scalar',j,n,ceil(peak*10**9))
