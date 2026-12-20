"""Exact first-head common predictor. All inputs rational."""
from fractions import Fraction as R
from functools import lru_cache

def split_prediction(q,L,lo,hi,f,g,B,S,chi,k,Q,rate,kmax,sl,M=8,N=16,alpha=R(1)):
    # For a single hinge take kmax=k, sl=0. All tests use closed intervals.
    assert 0 < q < L and 0 < B < R(1,2) and 0 < Q and 0 < rate and 0 < k and 0<=sl<Q/k
    assert 0 < M and 0 < N
    V=Q*B*B/rate
    s=Q/k
    w=(kmax-(Q-kmax*sl)/(s-sl))*sl/Q
    assert 0 <= w <= 1
    pd=[]
    for j in range(int(q*N),int(L*N)+1):
        left=max(q,R(j,N));right=min(L,R(j+1,N))
        if right<=left:continue
        w0=min(R(65,32),R(2*j+1,2*N))
        start=(B+g*(R(1,2)-B)/f)*w0+(S*(lo+hi)/2+chi)/f
        H=[]
        for l in range(M):
            c=R(2*l+1,2*M)
            D1=start-s-2*c*B*(w0-s)
            D2=start-sl-2*c*B*(w0-sl)
            den=V*c*(1-c)
            v=w+max(R(0),min(1-w,alpha*D1/den+(1-w)/2))-max(R(0),min(w,-alpha*D2/den+w/2))
            H.append(v)
        if pd and pd[-1][2]==tuple(H):pd[-1]=(pd[-1][0],right,tuple(H))
        else:pd.append((left,right,tuple(H)))
    if not pd or pd[0][0]!=q or pd[-1][1]!=L or any(x[1]!=y[0] for x,y in zip(pd,pd[1:])):
        raise ValueError('incomplete coverage')
    return pd

def pole(a,b):
    if a<=0 and b<=0:return R(0)
    if a>=0 and b>=0:return a+b
    return max(a,b)**2/abs(a-b)

@lru_cache(4096)
def scaled(H,B,Q,rate,k,sl,kmax):
    V=Q*B*B/rate
    s=Q/k
    w=(kmax-(Q-kmax*sl)/(s-sl))*sl/Q
    M=len(H)
    vec=[];C=R(0)
    for l,hh in enumerate(H):
        c=R(2*l+1,2*M)
        a=R(l,M);b=a+R(1,M)
        def vals(t):
            t0=V/2*(c*c+(1-2*c)*t)
            return (s*(1-2*B*t)-(1+w-2*hh)*t0,sl*(1-2*B*t)+(2*hh-w)*t0,(w-hh)**2*t0-w*sl*(1-2*B*t))
        X,Y,Z=vals(a);x,y,z=vals(b)
        C+=Z+z
        vec.append((X,x,Y,y))
    return tuple(vec),w,C

def common(H,o,e,B,Q,rate,k,sl,kmax):
    vec,w,C=scaled(H,B,Q,rate,k,sl,kmax)
    M=len(H)
    C+=w*M*(o+e)
    d=(e-o)/M
    m0=R(0);m1=R(0)
    for X,x,Y,y in vec:
        n=o+d
        m1+=pole(o-X,n-x)
        if w:m0+=pole(Y-o,y-n)
        o=n
    return Q*B*(C+w*m0+(1-w)*m1)/(2*M)
