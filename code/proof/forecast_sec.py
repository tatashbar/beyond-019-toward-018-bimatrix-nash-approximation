"""Second verification. Integrals use primitives of step functions."""
from fractions import Fraction as F
from itertools import pairwise
from functools import cache

zero=F(0);one=F(1)

@cache
def params(n):
    if n!=51 and not 60<=n<=123:return None
    # left, right, left slope, right slope, breakpoint
    p=((37,32,45,65,48) if n<62 else (59,37,45,83,45) if n<65 else
       (77,37,27,105,35) if n<70 else (92,39,12,108,39) if n<75 else
       (100,38,0,110,38) if n<81 else (100,39,0,108,43) if n<94 else
       (100,40,0,100,48) if n<118 else (100,45,0,100,52))
    return tuple(F(i,100) for i in p)

def regions2(n,q,L):
    if n<65 or n>123:
        yield (q,L),None
        return
    points=q,F(77 if n<87 else 87 if n<118 else 94,100),F(85 if n<87 else 91 if n<118 else 98,100),F(107 if n<94 else 112,100),L
    if any(i>=j for i,j in pairwise(points)):raise ArithmeticError
    lengths=zero,F(-18 if n<70 else -13,100),None,F(77 if n<77 else 74 if n<87 else 70 if n<118 else 62,100)
    yield from zip(pairwise(points),lengths)

def split(n,regions):
    p=params(n)
    for span,pred in regions:
        if p is None:
            yield span,pred
            continue
        h,j,l,m,t=p
        cuts=set(span)
        for r,d in ((h,l),(j,m)):
            if d<0:raise ArithmeticError
            if d:
                for x in (one+r/d,one+(r-1)/d):
                    if span[0]<x<span[1]:cuts.add(x)
        for piece in pairwise(sorted(cuts)):yield piece,pred

def mass(start,end,pred,B,Q,R):
    v=abs(pred)
    c=start*(1-v)+end*v
    def segment(x,y,w):
        top=min(w,F(1,2))
        H=Q*B*B/R*top*(1-top)
        L=max(x,y)
        Z=abs(x-y)/(2*w)-H if w else zero
        values=[zero,w*(L-w*Z)]
        if Z>0 and 0<L<2*w*Z:values.append(L*L/(4*Z))
        return max(values)
    return B*Q*(v*(start+c)/2+segment(-start,-c,v)+segment(c,end,1-v))

def bound(start,end,B,w,Q,R,mean,par,area):
    if not w:return zero
    h,j,l,m,t=par
    if not zero<t<one or not 0<w<=B:raise ArithmeticError
    z=w/B
    charge=2*Q/B*(l*(t*w)**2/2+m*(w*w-(t*w)**2)/2)
    if charge>=R:raise ArithmeticError('forecast')
    V=Q*w*w/(R-charge)
    def clip(x):return min(one,max(zero,x))
    pred=[(zero,t,clip(h+l*(1-mean))),(t,one,clip(j+m*(1-mean)))]
    def integral(g,x=None):
        # ||g||² or (K g)(x)
        moment=sum(v*(b*b-a*a)/2 for a,b,v in g)
        if x is None:
            p=zero
            q=-z*moment*moment
            for a,b,v in reversed(g):
                u=p+v*(b-a)
                q+=(b-a)*(u*u+u*p+p*p)/3
                p=u
            return q
        value=-z*x*moment
        for a,b,v in g:
            y=max(a,min(b,x))
            value+=v*((y*y-a*a)/2+x*(b-y))
        return value
    def aff(t):
        return start*(1-t)+end*t+V*(t*(2-z-t)/2-2*integral(pred,t))
    cost=V*integral(pred)
    for a,b,val in pred:
        f,g=aff(a),aff(b)
        bonus=max(zero,aff((a+b)/2)-(f+g)/2)
        cost+=area(f+bonus,g+bonus,b-a)
    d=abs(start-end)
    if d>2*V*(1-z/2):
        # For ascending chords use the negative discrepancy, with complemented prediction and set.
        x=clip(start/(start-end))
        pieces=[]
        for a,b,s in pred:
            if start<end:s=one-s
            c=max(a,min(b,x))
            pieces.extend(((a,c,one-s),(c,b,-s)))
        p=min(one,one/(2*z))
        curvature=d-2*V*p*(1-z*p)
        guess=area(start,end,one)+V*integral(pieces)
        loss=(2*V*integral(pieces,x))**2/(2*curvature)
        cost=min(cost,guess+loss)
    return Q*w*cost
