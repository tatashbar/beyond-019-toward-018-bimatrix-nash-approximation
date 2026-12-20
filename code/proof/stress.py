"""Test the fixed row 15 with a recomputed gain at the requested target."""
from fractions import Fraction as F
from pathlib import Path
from joint import split_prediction,common

(y,f,g,k,p,rho,nu,omega,Q,K,C,V,B,eps,sl,extra,k2,Q2)=map(F,Path(__file__).with_name("prior73.txt").read_text().splitlines()[14].split())
from sys import argv
r=F(argv[1])
q=r/(1-r)
gamma=F('.2617')
S=1/(4*gamma)-F('.5')
d=r*(1+gamma)
u,w=F(11498233,20237392),F('.5')
chi=F('.00125')
step=F('.000042')
B2=F('.5')-B
x=2*(B*u+B2*w)
def pos(x):return max(F(0),x)
def sq(x):return pos(x)**2
# Round E0 down by evaluating the maximizing expression at one point.
e=F('.000502')
sigma=F('.835')
if not 0<V<k*sigma:raise ValueError
Q=min(q+V,q/(1-V/(k*sigma)))
E0=e*(V-e)*(r*q+e)/(q*sigma*r*(q+e))
eta=V/sigma
kfull=k+eps
s=Q/k
wh=(Q-kfull*sl)/(s-sl)
zeta=1-kfull-eta
gap=E0/zeta
m=g*B2*w+S*y+chi
ans=((F('.5')-gamma)*(F('.5')-B*f-B2*g)+S*(E0-d-r*y))*y
if x>F('1.38') or S*y>x/2:raise ValueError('tail not zero')
ans+=u*C*pos(B*f*u+m-K)-p*(x-y)-(rho-nu*(w-y))*(u-w)
ans+=step+chi*((1-r)*(y-q)+F('.0000014')-x/2-y/5)
for i,(W,h,A,o,mu,rate) in enumerate(((f,B,f,(f*B*u+m)/f,u,r-C),(g,B2,g*(1-B)-B*f,B2*w-B*u+(S*y+chi)/g,w,r+nu/(B2*g)))):
    b=o-2*h*mu
    ans+=mu*h*(A-h*W-W*(d+r*mu))
    ans+=W*(eta*(sq(o)-sq(b))+zeta*(sq(o-gap)-sq(b-gap)+4*h*mu*gap))/4
    for t,wt in ((s,wh),(sl,kfull-wh)):
        start=o-t*A/W
        end=b-t*(A-2*h*W)/W
        ans+=W*wt*(sq(start)-sq(end))/4
        if i==1:
            a=h*(pos(start)+pos(end))/2 if start*end>=0 else h*max(start,end)**2/(2*abs(start-end))
            A1=Q*h*abs(start-end)/2
            J=Q*Q*h**3/(4*rate)
            P=Q*a+J/12
            if A1>J and start*end<0:
                t0=max(start,end)/abs(start-end)
                P-=J*t0**2*(1-t0)**2*pos(1-J*(1-2*t0)**2/(A1-J/2))
            ans+=W*t*wt*P/Q
    if i==0:
        pieces=split_prediction(q,1/q,F('.429'),y,f,g,B,S,chi,k,Q,rate,kfull,sl,M=4)
        H=next(h0 for l,h,h0 in pieces if l<w<=h)
        ans+=f*common(H,o,b,B,Q,rate,k,sl,kfull)
if not (u>=q and u<=1/q and q<=w<=1/q and 0<sl<s<=1 and 0<wh<kfull and zeta>0):raise ArithmeticError
print(r,'floor of lower estimate in billionths',ans*10**9//1)
if r<=F('.186') and ans<=0:raise ArithmeticError
