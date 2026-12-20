"""Exact lower bound for the scalar expression H at one failed candidate.
All prices are fixed by row 27. No optimizer or game input is needed.
"""
from fractions import Fraction as F
from pathlib import Path
r,gamma,ref=map(F,['.18888','.25848','.875'])
q=r/(1-r)
L,S,d=1/q,1/(4*gamma)-F(1,2),r*(1+gamma)
data=[tuple(map(F,line.split())) for line in Path("failed_018888.txt").read_text().splitlines()]
hi,f,g,k,p,rho,nu,om,Q,K,fee,V=data[26]
lo=data[25][0]
u,w,y=map(F,('1.238','1.278','1.058'))
if not (q<=u<=L and q<=w<=L and lo<=y<=hi and V==F('.0735')):
    raise ArithmeticError("point outside domain")
P=lambda a:max(F(0),a)
def theta(e):
    return ((V-e)*(r*q+e)+P((V-r*q)/2-e)**2)/(ref*r*(q+e))
vals=[(L*e,theta(e)) for e in (F(i,10000) for i in range(736))]
def cost(t):
    return max(x*((1+t)*th-t) for x,th in vals)
eta=theta(0)
z=1-k-eta
gap=cost(F(0))/z
A=(2-f-g)/4
penalty=S*sum(cost(P(-A)/(1+2*j*S/24)**2) for j in range(1,25))/24
x=(u+w)/2
val=y*((F(1,2)-gamma)*P(A)+penalty-S*(d+r*y))+P(S*y-x/2)**2/(4*(1+q*x))
val-=(p+om*y)*(x-y)+(rho-nu*(w-y))*(u-w)
val+=L*fee*P((f*u+g*w)/4+S*y-K)
for weight,a,mu,o,rate in [(f,f,u,(f*u+g*w+4*S*y)/(4*f),r),(g,(3*g-f)/4,w,(w-u)/4+S*y/g,r+4*nu/g)]:
    e=o-mu/2
    s=o-Q*a/(k*weight)
    t=e-Q*(a-weight/2)/(k*weight)
    val+=mu*((P(a)**2-P(a-weight/2)**2)/(4*weight)-weight*(d+r*mu)/4)
    val+=weight/4*(eta*(P(o)**2-P(e)**2)+z*(P(o-gap)**2-P(e-gap)**2+gap*mu)+k*(P(s)**2-P(t)**2))
    # Lower bound by an attainable initial or final segment in the supremum.
    s,t=max(s,t),min(s,t)
    b=F(1) if t>=0 else F(0) if s<=0 else s/(s-t)
    val+=weight*(Q*(b*s+(t-s)*b*b/2)/4+Q**2/(64*rate)*(F(1,48)-b*b*(1-b)**2/4))
print('Failed target 0.18888, row 27, floor of scalar lower bound in billionths',val*10**9//1)
if val<=F(1,100000):
    raise ArithmeticError('no obstruction at proposed margin')

# A separating lower bound for every admissible pair of prices if
# we drop the new credit but retain the successful parameter table.
row=Path('bands.txt').read_text().splitlines()[26]
_,f,g,k,_,_,_,_,Q,K,_,_=map(F,row.split())
r,gamma,z=map(F,['.1889','.25845','.82'])
alpha,beta=r*(1+1/z),r*(1+z)
if not (f+g>=2 and r/(1-r)<=z<k/r-1):
    raise ArithmeticError('bad slope')
I=sum((P(a)**2-P(a-h/2)**2)/(4*h) for a,h in ((f,f),((3*g-f)/4,g)))
constant=I*(Q-beta*Q/k)
slope=1-alpha-gamma*r-F(1,2)-I*P(alpha-beta*Q/k)/(z*K)
print('Unshifted row 27. Lower bound coefficients rounded DOWN in millionths:',constant*10**6//1,slope*10**6//1)
if constant<=0 or slope<0:
    raise ArithmeticError('separating lower bound lost')
