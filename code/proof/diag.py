"""Independent integrations of a lower bound on the band-16 diagonal scalar test."""
from fractions import Fraction as F
from pathlib import Path
def require(condition):
    if not condition:raise ArithmeticError("witness check")
def pos(x):return max(F(0),x)
data=[list(map(F,line.split())) for line in Path("bands.txt").read_text().splitlines()]
top,f,g,k,p,rho,nu,om,Q,K,fee,V,B,ep,sl,_,k2,Q2,ep2,sl2=data[15]
a=F('.44')
require(data[14][0]<a==top and V==F('.012'))
G=F('.2617')
S=1/(4*G)-F('.5')
b=F('.5')-B
chi=F('.000625')
M=B*f+b*g
e=F('.0062')
def area(l,h,length):
    if min(l,h)>=0:return length*(l+h)/2
    if max(l,h)<=0:return F(0)
    return length*max(l,h)**2/(2*abs(l-h))
def check(r):
    q=r/(1-r)
    d=r*(1+G)
    E=e*(V-e)*(r*q+e)/(q*F('.48')*r*(q+e))
    val=a*((F('.5')-G)*pos(F('.5')-M)-S*(d+r*a)+S*E)
    val+=F('.000028')+chi*((1-r)*(a-q)+F('.0005')-F('.7')*a)
    for A,W,T,L,k0,eps,s in [(f,(M+S)*a+chi,f,B,k,ep,sl),((1-B)*g-B*f,(g*(b-B)+S)*a+chi,g,b,k2,ep2,sl2)]:
        t=k0+eps;z=(q+V)/k0;w=(q+V-t*s)/(z-s)
        require(0<w<t and z>s>0 and t*s<q+V and A>=2*T*L>0)
        v=W-2*T*L*a;P=A-2*T*L
        area1=(A+P)*L/2+(1-t)*area(W,v,L)
        area1+=(t-w)*area(W-s*A,v-s*P,L)+w*area(W-z*A,v-z*P,L)
        area1+=T*E*min(L,pos(-v/(2*T*a)))
        # Independent integration. H_0 is the maximum of four affine lines.
        pts={F(0),L}
        for h in (F(0),s,z):
            if h!=a:pts.add(max(F(0),min(L,(W-h*A)/(2*T*(a-h)))))
        def lines(u):
            R=A-2*T*u;U=W-2*T*a*u
            return max(R,R+(1-t)*U,R+(1-w)*U-(t-w)*s*R,(1-q-V)*R+U)
        area2=F(0)
        for l,h in zip(sorted(pts),sorted(pts)[1:]):
            area2+=(h-l)*((lines(l)+lines(h))/2+T*E*(W<T*a*(l+h)))
        require(area1==area2)
        val+=a*(area1-T*L*(d+r*a))
    return val
for r,threshold in [(F('.186'),48974),(F('.18605'),13591)]:
    result=check(r)
    require(result*10**9>threshold)
    print("Diagonal",r,result,"floor in billionths",result*10**9//1)

