"""Separate implementation of the first-interval predictors and bounds."""
from fractions import Fraction as F
from itertools import pairwise
from functools import lru_cache

def ranges(q,L,low,high,row,S,chi,r,low_label,rate,N=16,M=8,alpha=F(1)):
    cuts=[q]+[F(j,N) for j in range(1,1+int(N*L)) if q<F(j,N)<L]+[L]
    step=F(1,M)
    s=row.Q/row.k
    t=row.share if low_label else F(0)
    a=row.ratio*t/(row.k*(s-t))
    if not 0<=a<=1:raise ValueError('first-head weights')
    h=row.b
    v=row.Q*h*h/rate
    current=None
    for left,right in pairwise(cuts):
        x=min(F(65,32),F(2*int((left+right)*N/2)+1,2*N))
        W=(row.g*row.c*x+S*(low+high)/2+chi)/row.f
        coeff=[]
        for j in range(M):
            u=(j+F(1,2))*step
            e=(1-2*u)*h*x+W
            scale=alpha/(v*u*(1-u))
            h1=max(F(0),min(1-a,(1-a)/2+scale*(e-s*(1-2*h*u))))
            h0=max(F(0),min(a,a/2+scale*(e-t*(1-2*h*u))))
            coeff.append(h1+h0)
        if current is not None and current[1]==tuple(coeff):
            current=(current[0][0],right),tuple(coeff)
        else:
            if current is not None:yield current
            current=(left,right),tuple(coeff)
    if current is not None:yield current

def area(v,w):
    if min(v,w)>=0:return (v+w)/2
    if max(v,w)<=0:return F(0)
    crossing=v/(v-w)
    return (v*crossing if v>0 else w*(1-crossing))/2

def common2(H,start,mu,length,Q,rate,weights):
    # weights is ((s,wh),(sl,kmax-wh)), or ((s,k),(0,0)).
    (s,wh),(t,wl)=weights
    b=wh*s/Q
    a=1-b
    if not 0<=b<=1 or a!=wl*t/Q:raise ValueError("weight partition")
    M=len(H)
    out=0
    for j,p in enumerate(H):
        arr=[]
        for l in [j,j+1]:
            z=F(l,M)
            # tangent equals parabola plus (z-c)^2 times V/2
            W=(z*(1-z)+F(1,4*M*M))*Q*length**2/(2*rate)
            mean=start-2*length*mu*z
            D=mean-t*(1-2*length*z)
            E=mean-s*(1-2*length*z)
            empty=p*p*W
            low=a*D+(a-p)**2*W
            both=a*D+b*E+(1-p)**2*W
            arr.append((low,empty-low,both-low))
        out+=sum(x[0] for x in arr)/2+area(*(x[1] for x in arr))+area(*(x[2] for x in arr))
    return Q*length*out/M
