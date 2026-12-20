"""Lower bounds for a fixed trial or the old half-centered objective."""
from fractions import Fraction as F
from pathlib import Path
def trial(name,r,index,x1,x2,y,all_prefixes=False,drop_variance=False):
    data=[list(map(F,line.split())) for line in Path(name).read_text().splitlines()]
    r,x1,x2,y=map(F,(r,x1,x2,y))
    top,f,g,k,p,rho,nu,om,Q,K,C,V,B=data[index-1]
    G,ss,H,D=map(F,('.2617','.835','.065','.023'))
    q,S=r/(1-r),1/(4*G)-F(1,2)
    L,d,m=1/q,r*(1+G),1-G
    if not (q<=min(x1,x2)<=max(x1,x2)<=L and data[index-2][0]<=y<=top and y>F('.83') and V==F('.069')):
        raise ArithmeticError('domain')
    pos=lambda x:max(0,x)
    def theta(e):
        return ((V-e)*(r*q+e)+pos((V-r*q)/2-e)**2)/(ss*r*(q+e))
    samples=[(e*L,theta(e)) for e in (F(j,10000) for j in range(691))]
    def cost(t):
        return max(h*((1+t)*th-t) for h,th in samples)
    eta=theta(0)
    z=1-k-eta
    gap=cost(0)/z
    b=F(1,2)-B
    A=F(1,2)-B*f-b*g
    penalty=S*sum(cost(pos(-A)/(1+2*j*S/24)**2) for j in range(1,25))/24
    x=2*(B*x1+b*x2)
    U=S*y-x/2
    val=y*((m-F(1,2))*pos(A)+penalty-S*(d+r*y))
    val+=((1-D/H)*pos(U)**2+D/H*pos(U+H)**2)/(4*(1+q*x))
    val-=(p+om*y)*(x-y)+(rho-nu*(x2-y))*(x1-x2)
    val+=x1*C*pos(f*B*x1+g*b*x2+S*y-K)
    for j,(w,h,a,mu,o,R) in enumerate([(f,B,f,x1,(f*B*x1+g*b*x2+S*y)/f,r-C),(g,b,(1-B)*g-B*f,x2,b*x2-B*x1+S*y/g,r+nu/(g*b))]):
        e=o-2*h*mu
        s=o-Q*a/(k*w)
        t=e-Q*(a-2*h*w)/(k*w)
        val+=mu*((pos(a)**2-pos(a-2*h*w)**2)/(4*w)-w*h*(d+r*mu))
        val+=w/4*(eta*(pos(o)**2-pos(e)**2)+z*(pos(o-gap)**2-pos(e-gap)**2+4*h*gap*mu)+k*(pos(s)**2-pos(t)**2))
        if all_prefixes and j==0:
            # Keep the original order. The predictor starts at the LEFT endpoint.
            def Bump(tau):
                return Q*h*h*(tau-tau*tau/2)**2/(2*R)
            def mean(a,b):
                if a==b:return pos(a)
                return (pos(b)**2-pos(a)**2)/(2*(b-a))
            def lower(l,r):
                # Drop the strip [l,r]. Use monotone lower bounds on both bumps.
                u1,u2=Bump(l),Bump(1-r)
                p1,p2=s+l*(t-s),s+r*(t-s)
                return l*(u1+mean(s-u1,p1-u1))+(1-r)*mean(p2+u2,t+u2)
            val+=w*Q*h*min(lower(F(i,128),F(i+1,128)) for i in range(128))
            continue
        s,t=max(s,t),min(s,t)
        # Test the chord's positive set. Use no kernel credit for the .1882 test.
        u=F(1) if t>=0 else F(0) if s<=0 else s/(s-t)
        val+=w*Q*h*(u*s+(t-s)*u*u/2)
        if not drop_variance:
            val+=w*Q**2*h**3/R*(F(1,48)-u*u*(1-u)**2/4)
    mode='chord terms only' if drop_variance else 'all prefix estimates' if all_prefixes else 'half-centering'
    print(name,'row',index,'x1 x2 y',x1,x2,y,mode,'lower bound, floor in billionths',val*10**9//1)
    if val<=0:raise ArithmeticError('no obstruction')
trial('failed_018825.txt','.18825',50,'.7699','.7652','.952')
trial('bands.txt','.18825',62,'.8172','.7888','1.070001')

trial('failed_018825.txt','.18825',50,'.77','.82','.952001')
trial('failed_018825.txt','.18825',50,'.6973','.82','.952001',True)
trial('failed_01882.txt','.1882',62,'.8189','.8','1.070001',drop_variance=True)
