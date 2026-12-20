"""Exact estimates for the two fast-interval predictors. Row numbers are one-based."""
from fractions import Fraction as R
from functools import cache

# end row, split v, left level H, left slope L, right level F, right slope M, in hundredths
TABLE=((61,48,37,45,32,65),(64,45,59,45,37,83),(69,35,77,27,37,105),
       (74,39,92,12,39,108),(80,38,100,0,38,110),(93,43,100,0,39,108),
       (117,48,100,0,40,100),(123,52,100,0,45,100))

@cache
def setting(row):
    if row == 51 or 60<=row<=123:
        return next(tuple(R(x,100) for x in p) for last,*p in TABLE if row<=last)

def modes(row,q,L):
    if not 65<=row<=123:return [(q,L,None)]
    x,y=(77,85) if row<=86 else (87,91) if row<=117 else (94,98)
    z=107 if row<=93 else 112
    v=77 if row<=76 else 74 if row<=86 else 70 if row<=117 else 62
    p=[q,R(x,100),R(y,100),R(z,100),L]
    return list(zip(p,p[1:],(R(0),R(-18 if row<=69 else -13,100),None,R(v,100))))

def refine(row,pieces):
    u=setting(row)
    if not u:return pieces
    v,H,L,F,M=u
    if not (0<=v<=1 and 0<=L and 0<=M):raise ArithmeticError('forecast')
    cuts={1+(a-b)/d for a,d in ((H,L),(F,M)) if d for b in (0,1)}
    def split(l,r,mode):
        p=[l]+sorted(c for c in cuts if l<c<r)+[r]
        return zip(p,p[1:],[mode]*(len(p)-1))
    return [item for p in pieces for item in split(*p)]

def prefix(a,b,v,Q,rate,B):
    """Upper bound on a prefix using discrepancy masses."""
    V=Q*B*B/rate
    c=a+(b-a)*v
    def charge(l,r,A):
        u=min(r,max(l,R(1,2)))
        D=V*u*(1-u)-abs(b-a)/2
        length=r-l
        t=min(length,max(R(0),-A/(2*D))) if D<0 else length
        return max(R(0),t*(A+t*D))
    return Q*B*(v*(a+c)/2+charge(0,v,-min(a,c))+charge(v,1,max(b,c)))

def later(a,b,B,w,Q,rate,x,u):
    if not w:return R(0)
    v,H,L,F,M=u
    z=w/B
    rr=rate-Q*w*z*(L*v*v+M*(1-v*v))
    if rr<=0:raise ArithmeticError('second predictor rate')
    V=Q*w*w/rr
    h=max(R(0),min(R(1),H-L*(x-1)))
    f=max(R(0),min(R(1),F-M*(x-1)))
    g=h-f
    one=R(1)
    def W(s,t):
        l,r=sorted((s,t))
        return l*l*((3*r-l)/6-z*r*r/4)
    def norm(f,g):
        return f*f*W(one,one)+2*g*f*W(v,one)+g*g*W(v,v)
    score=V*norm(f,g)
    for l,r,j in ((R(0),v,h),(v,R(1),f)):
        q2=V*(j-R(1,2))
        q1=b-a+V*((1-2*f)*(1-z/2)+g*(z*v*v-(2*v if l==0 else 0)))
        q0=a if l==0 else a-V*g*v*v
        def line(t):return q0+t*(q1+t*q2)-min(0,q2)*(r-l)**2/4
        i,j=sorted((line(l),line(r)))
        score+=(r-l)*((i+j) if i>=0 else (j*j/(j-i)) if j>0 else R(0))/2
    d=abs(b-a)
    if d>V*(2-z):
        c=a
        if b>a:c,f,g=-a,1-f,-g
        s=min(one,max(R(0),c/d))
        def K(t):return s*t-s*s/2+max(R(0),s-t)**2/2-z*s*t*t/2
        psi=W(s,s)-2*f*W(s,one)-2*g*W(s,v)+norm(f,g)
        slope=2*(K(s)-f*K(one)-g*K(v))
        curv=d-2*V*min(1-z/2,1/(4*z))
        linear=max(R(0),(a+b)/2) if a*b>=0 else max(a,b)**2/(2*d)
        score=min(score,linear+V*psi+(V*slope)**2/(2*curv))
    return Q*w*score
