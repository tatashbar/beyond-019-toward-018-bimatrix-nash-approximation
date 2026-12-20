"""Independent finite tests of own-mean centering and sign-mask estimates.
Run with Python 3.10+ from a directory containing forecast.py and forecast_sec.py
or pass their directory as argument. No third-party modules required.
"""
from fractions import Fraction as F
from itertools import product
from sys import argv,path
if len(argv)>1:path.insert(0,argv[1])
import forecast as P
import forecast_sec as S
def check(ok,what):
    if not ok:raise AssertionError(what)
def relu(a,b,w):
    if max(a,b)<=0:return F(0)
    if min(a,b)>=0:return w*(a+b)/2
    return w*max(a,b)**2/(2*abs(a-b))
def tower():
    # Four conditional averages on nested dyadic blocks. The coarsest first-tail block has 16 points.
    n=16; ns=range(n)
    def proj(x,D):return [sum(x[(j//D)*D:(j//D+1)*D])/D for j in ns]
    trials=0
    for b in range(4):
        a=[F(1+(j**2+11*j+b*13+7*j*b)%31,8) for j in ns]
        c=[proj(a,D) for D in (1,2,4,8)]
        scales=[F(k,10) for k in (1,3,2,4)]
        mean=[sum(v*g[j] for v,g in zip(scales,c)) for j in ns]
        var=sum(v*(g[j]-mean[j])**2 for v,g in zip(scales,c) for j in ns)
        for i in range(21):
            s=F(i,20)
            A=[sum(max(0,min(w,s-sum(scales[:k])))*(g[j]-mean[j])
                   for k,(w,g) in enumerate(zip(scales,c))) for j in ns]
            check(sum(A)==0,('center',b,i))
            check(0<=sum(A[j]*mean[j] for j in ns)<=s*var,('linear',b,i))
            for t in mean:
                check(sum(A[j] for j in ns if mean[j]>=t)>=0,('threshold',b,i,t));trials+=1
    return trials

def masks():
    # Integrate the kernel by cumulative primitives. Include cases z<1/2.
    # The two valid diagonal estimates need not coincide for these short intervals.
    count=diff=0
    B,Q,R=F(3,10),F(2,7),F(1,5)
    # Each distinct predictor pair occurs exactly once.
    selected=(51,62,65,70,75,81,94,118)
    check(len(selected)==len(set(map(P.setting,selected))) and
          set(map(P.setting,selected))==set(P.setting(i) for i in range(1,129))-{None},'settings')
    for i in selected:
        v,h,L,j,M=P.setting(i)
        for z in (F(1,9),F(2,5),F(1,2),F(4,5),F(1)):
            w=B*z
            rate=R-Q*B*z*z*(L*v*v+M*(1-v*v))
            V=Q*w*w/rate
            for k,(aa,bb) in enumerate(((1,1),(2,-3),(-1,2),(3,-1),(-1,1),(0,0))):
                a,b=aa*V,bb*V
                x=(F(8,9),F(1,3),F(9,4),F(2,3),F(4,3),F(1))[k]
                p=P.later(a,b,B,w,Q,R,x,P.setting(i))
                q=S.bound(a,b,B,w,Q,R,x,S.params(i),relu)
                diff+=p!=q
                check(p>=q and (p==q or z<F(1,2)),('diagonal',i,z,x,p,q))
                # Partition at v plus every fifth, and try every sign pattern.
                nodes=sorted(set([v]+[F(d,5) for d in range(6)]))
                intervals=list(zip(nodes,nodes[1:]))
                for bits in product([0,1], repeat=len(intervals)):
                    linear=moment=tail=norm=F(0)
                    for (l,r),b0 in reversed(list(zip(intervals,bits))):
                        y=(l+r)/2;d=r-l
                        linear+=d*b0*((1-y)*a+y*b)
                        f=b0-max(0,min(1,h+L*(1-x) if r<=v else j+M*(1-x)))
                        moment+=d*f*y
                        norm+=d*(tail**2+d*f*tail+d*d*f*f/3)
                        tail+=d*f
                    truth=Q*w*(linear+V*(norm-z*moment**2))
                    check(truth<=q,('sign mask',i,z,k,bits,p,q,truth));count+=1
    return count,diff
if __name__=='__main__':
    print('Conditional threshold tests:',tower())
    print('Sign masks, unequal bounds:',*masks())
