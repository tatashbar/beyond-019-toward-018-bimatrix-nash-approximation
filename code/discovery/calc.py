from fractions import Fraction as F
import numpy as np,sys,ctypes as ct
from functools import lru_cache
from scipy.optimize import linprog
from pathlib import Path
from scipy import sparse
bill=ct.CDLL('./temp.so').bill
bill.argtypes=[ct.c_double]*12+[ct.c_int]
bill.restype=ct.c_double
lines=[list(map(F,i.split())) for i in open("regret-018875/bands.txt")]
pos=lambda x:np.maximum(x,0)
R,G,sg,V1,V2,H,D,E=map(F,sys.argv[2:10])
Q0=R/(1-R);SS=1/(4*G)-F(1,2)
r,ga,ss,v1,v2,h,d0,e1=map(float,(R,G,sg,V1,V2,H,D,E))
S=.25/ga-.5;q=r/(1-r);L=1/q;m=1-ga;d=r*(1+ga)
for a in range(83):
 lines[a][11]=V2 if a>=32 else V1 if a>=11 else F('.001')
 if a>=32 and a<72:lines[a][10]=F(".006")
 if a<11:lines[a][10]=F(".009")
for a in (4,5,6):
 lines[a][1]-=F('.009');lines[a][2]-=F('.009')
for a in [9,10,12,13,14,31,51,52,53,54,55,56,57]:
 B=lines[a][-1]
 shift=F('.012') if a in (9,10,31) else F('.008') if a<56 else F('.004')
 lines[a][1]-=shift;lines[a][2]+=shift*B/(F('.5')-B)
for row, val in {49:-60,50:-58,51:-50,56:17,59:-9,61:2,62:1,68:-10,69:22}.items():
 a=row-1; B=lines[a][-1]
 lines[a][1]+=F(val,10000)
 lines[a][2]-=F(val,10000)*B/(F('.5')-B)
data=np.array(lines,dtype=float)
def cap(y):
 return min(d0,r*max(y-.45,0)**2/y,e1+r*max(y-.68,0)**2/y)
def chi(a):
 return .02/(2**(a//2)) if a<8 else .0025 if a==8 else 0.
def lo(a):
 return q if a==0 else .44998 if a==11 else .82998 if a==32 else data[a-1,0]
def hi(a):return data[a,0] or L
def spec(a,k,f,g,B):
 u,ff,gg,kk,p,rho,mu,om,Q,_,fee,V,b=data[a]
 K=(B*f+(.5-B)*g)*(.84 if a<11 else .85 if a<19 else .93 if a<32 else 1.275 if a<54 else 1.28+.0085*(a-54) if a<72 else 1.60)+S*(u or L)+chi(a)
 Q=min(Q,q) if a<11 else min(q+V,q/(1-V/(k*ss)))
 return Q,K,fee
def findk(a,f,g,B,eps=.000022):
 k=data[a,3];V=data[a,11]
 dd=cap(lo(a))
 def cost(k,N=82):return bill(r,ga,f,g,k,*spec(a,k,f,g,B),B,h*dd/d0,dd,float(chi(a)==0),N)
 for j in range(6):
  b=cost(k)
  if abs(b+eps)<.0000006:break
  k-=np.clip((b+eps)*.0001/(cost(k+.0001)-b+1e-15),-.04,.04)
 k=min(k,r*(q+V)/(r*q+V)-.000001)
 k=np.floor(k*1e7)/1e7
 return k,cost(k,360)
@lru_cache(None)
def cost0(V,t):
 e=np.linspace(0,V,501)
 th=((V-e)*(r*q+e)+pos((V-r*q)/2-e)**2)/(ss*r*(q+e))
 return ((1-r)/r*e*((1+t)*th-t)).max()+1e-9
def scalar(a,x1,x2,y,f,g,B,k,Q,K,fee,V,p,rho,mu,forced=None):
 B2=.5-B;x=2*(B*x1+B2*x2);c=chi(a)
 eta=(V*r*q+pos((V-r*q)/2)**2)/(ss*r*q)
 E0=cost0(V,0);gap=E0/(1-k-eta)
 raw=.5-f*B-g*B2
 val=((m-.5)*pos(raw)+S/24*sum(cost0(V,pos(-raw)/(1+2*j*S/24)**2) for j in range(1,25))-S*(d+r*y))*y
 U=S*y-x/2
 val+=pos(U)**2/(4*(1+q*x))-p*(x-y)-(rho-mu*(x2-y))*(x1-x2)+(x1)*fee*pos(f*B*x1+g*B2*x2+S*y+c-K)
 if hi(a)>.45:val+=d0/h*(pos(U+(d0 if hi(a)>.68 else e1)*h/d0)**2-pos(U)**2)/(4*(1+q*x))
 val+=(.000114 if a in [9,10] else 0)+c*((1-r)*(y-q)+.0000014-x/2-.20*y)
 for W,A,u,o,rate,b0 in ((f,f,x1,(f*B*x1+g*B2*x2+S*y+c)/f,r-fee,B),(g,(1-B)*g-B*f,x2,B2*x2-B*x1+(S*y+c)/g,r+mu/(g*B2),B2)):
  e=o-2*b0*u
  l=o-Q*A/(k*W);b=e-Q*(A-2*b0*W)/(k*W)
  z=1-k-eta
  J=np.where(np.minimum(l,b)>=0,l+b,np.maximum(pos(l),pos(b))**2/np.maximum(abs(l-b),1e-16))*b0/2
  val+=u*((pos(A)**2-pos(A-2*b0*W)**2)/(4*W)-W*(d+r*u)*b0)
  val+=W/4*(eta*(pos(o)**2-pos(e)**2)+z*(pos(o-gap)**2-pos(e-gap)**2+4*b0*gap*u)+k*(pos(l)**2-pos(b)**2))
  pen=Q*J+Q**2*b0**3/(48*rate)
  hh=pos(-l*b)/np.maximum((l-b)**2,1e-18)
  AA=Q*abs(l-b)*b0/2;BB=Q**2*b0**3/(4*rate)
  pen-=np.where(AA>BB,BB*hh*hh*pos(1-BB*(1-4*hh)/np.maximum(AA-BB/2,1e-14)),0)
  if u is x1 and 46<=a<72:
   def mean(l,b):
    return np.where(np.minimum(l,b)>=0,l+b,np.maximum(pos(l),pos(b))**2/np.maximum(abs(l-b),1e-16))/2
   rhs=Q*b0*b0/rate
   def pred(t):
    mid=l+(b-l)*t
    L0=rhs*(t-t*t*.5)**2/2
    R0=rhs*(1-t-(1-t)**2*.5)**2/2
    return Q*b0*(t*(mean(l-L0,mid-L0)+L0)+(1-t)*mean(mid+R0,b+R0))
   high=pred(.71 if a<59 else .66)
   l,b=b,l
   low=pred(.18 if a<51 else .13)
   pen=np.where(x2<=.77,pred(0),np.where(x2<=.92,low,np.where(x2>=1.12,high,pen)))
  val+=W*pen
 return val
