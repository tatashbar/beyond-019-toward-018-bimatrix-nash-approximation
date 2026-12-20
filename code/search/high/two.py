"""Floating-point search helpers for the 0.18630 upper-band trials.
Use replay.sh. Rational verification is performed separately.
"""
from single import single
import os
os.environ.update(ADD='1',UP='1',EPS='.016',ET='.060',
                  LAM='.266',CO='.68',SPL='.48',TOP='.009',ON='.100',
                  PRE='46',AL='.35')
from pre2 import secondary
from prefix_num import prefixbound
from fractions import Fraction as F
import numpy as np,sys
from functools import lru_cache
from scipy.optimize import linprog
from pathlib import Path
from scipy import sparse
base=[list(map(F,l.split())) for l in Path('points').read_text().splitlines()]
data=np.array([row[:13] for row in base],dtype=float)
highspec={}
def share(a):return highspec[a][1]
def highfee(a):return highspec[a][2]
def second(a,k):return min(k,highspec[a][0])
def gain(a,k):return min(q+v2,q/(1-v2/(k*ss)))
def mod(a):return 32<=a<79
pos=lambda x:np.maximum(x,0)
R,G,sg,V1,V2,H,D,E=map(F,sys.argv[2:10])
Q0=R/(1-R);SS=1/(4*G)-F(1,2)
r,ga,ss,v1,v2,h,d0,e1=map(float,(R,G,sg,V1,V2,H,D,E))
S=.25/ga-.5;q=r/(1-r);L=1/q;m=1-ga;d=r*(1+ga)
def cap(y):
 return min(d0,r*max(y-.45,0)**2/y,e1+r*max(y-.68,0)**2/y)
def chi(a):
 return .02/(2**(a//2)) if a<8 else .0025 if a==8 else 0.
def lo(a):
 return q if a==0 else .44998 if a==11 else .62998 if a==21 else data[31,0]-.00002 if a==32 else data[a-1,0]
def hi(a):return data[a,0] or L
def sig0(a):return .51 if 11<=a<21 else .665 if 21<=a<32 else ss
@lru_cache(None)
def cost0(V,t):
 ss=sig0(12) if V==v1 else sig0(21) if V==.028 else sig0(60)
 e=np.linspace(0,V,501)
 th=((V-e)*(r*q+e)+pos((V-r*q)/2-e)**2)/(ss*r*(q+e))
 return ((1-r)/r*e*((1+t)*th-t)).max()+1e-9
import os
lam=float(os.getenv("LAM",".166"))
ltop=float(os.getenv("TOP",".0067"))
SPL=float(os.getenv("SPL",".35"))
cold=float(os.getenv("CO",".665"))
epsvar=float(os.getenv('EPS','.009'))
on=float(os.getenv("ON",".065"))
@lru_cache(None)
def newcost(V,t):
 e=np.linspace(0,V,501)
 th=((V-e)*(r*q+e)+pos((V-r*q)/2-e)**2)/(ss*r*(q+e))
 return max(0,((1-r)/r*e*((1+t)*th-t)-cold*np.minimum(ltop,lam*(V-e))).max())+1e-9
def scalar(a,x1,x2,y,f,g,B,k1,Q1,k2,Q2,K,fee,V,p,rho,mu,forced=None):
 ss=sig0(a)
 B2=.5-B;x=2*(B*x1+B2*x2);c=chi(a)
 eta=(V*r*q+pos((V-r*q)/2)**2)/(ss*r*q)
 E0=cost0(V,0)
 raw=.5-f*B-g*B2
 val=(approximate(max(0,-raw))-S*(d+r*y))*y
 if a>=32:
  w0=on
  f0=(f*B*x1+g*B2*x2+S*y+c)/f
  g0=B2*x2-B*x1+(S*y+c)/g
  M1=np.minimum(B*x1,(f0-w0)/2);M2=np.minimum(B2*x2,(g0-w0)/2)
  dstar=.033;rem=2*B2*x2-g0;M2=B2*x2-(2*dstar*pos(rem+dstar)+pos(rem+on)**2-pos(rem+dstar)**2)/(4*on)
  A=(1-B)*g-B*f
  top=min(1,2*B/SPL);hbar=(B-SPL/4)/B if B>SPL/2 else B/SPL
  var=((B-SPL/3) if B>SPL/2 else B*top**2/3)-B*hbar**2
  C1=f*(hbar*B*x1-top*(B*x1-M1)-ltop*var/(4*epsvar))
  if os.getenv("ADD"):
   # Extra saving for W below sigma P on the first interval.
   sigma=Q1/k1
   for hh1 in [2.,4.,6.]:
    T0=min(B/2, SPL/2)
    new_h=(hbar*B-T0*T0/SPL)/(B-T0)
    var0=var+B*hbar*hbar-4*T0**3/(3*SPL*SPL)-(B-T0)*new_h**2
    cv=np.minimum(1,(hh1*(sigma-f0-1e-12)+np.minimum(0,2*T0*(1+hh1*(x1-sigma))))/SPL)
    amp=T0*(B-T0)/B
    varc=var0+amp*((1-new_h)**2+pos(new_h-cv)**2)
    # Weight 2 in Young product.
    varc=3*varc+1.5*(2*hh1/SPL*T0*x1)**2*(T0/2-T0*T0/(3*B))
    C1=np.maximum(C1,f*((new_h*(B-T0)+T0*cv)*x1-(B*x1-M1)-ltop*varc/(4*epsvar)))
   if os.getenv('UP'):
    hh1=1.5
    T0=min(B*.5,SPL/2)
    new_h=(hbar*B-T0*T0/SPL)/(B-T0)
    var0=var+B*hbar*hbar-4*T0**3/(3*SPL*SPL)-(B-T0)*new_h**2
    cv=np.minimum(1,(hh1*(f0-sigma-1e-12)+np.minimum(0,2*T0*(1+hh1*(sigma-x1))))/SPL)
    amp=T0*(B-T0)/B
    varc=var0+amp*((1-new_h)**2+pos(new_h-cv)**2)
    varc=3*varc+1.5*(2*hh1/SPL*T0*x1)**2*(T0/2-T0*T0/(3*B))
    C1=np.maximum(C1,f*((new_h*(B-T0)+T0*cv)*x1-(B*x1-M1)-ltop*varc/(4*(epsvar-ltop*hh1/SPL*amp))))
  if "BOOST" in os.environ:
   from gain import boost
   C1=np.maximum(C1,f*(boost(x1,f0,B,Q1/k1,SPL,epsvar,ltop,q)-(B*x1-M1)))
  C2=g*min(1,(1-A/g)/SPL)*M2
  Z=cold*S*y-C1-C2
  es=np.r_[.052,.060,.068,V]
  ns=(V-es)*(r*q+es)
  ps=ns*es/(q*ss*r*(q+es))
  ds=(q*ns+(V-r*q-2*es)*es*(q+es))/(q*ss*r*(q+es)**2)
  na=E0-ps-ds*(V-es);nk=-ds/lam
  vert=np.r_[0,(np.diff(na)/np.diff(nk))[::-1],(na/nk).max(),ltop]
  yv=pos(na[None,:]-nk[None,:]*vert[:,None]).max(axis=1)
  sc=E0/(1-k2-eta);end=g0-2*B2*x2
  NN=g*(B2*x2-(pos(g0)**2-pos(g0-sc)**2)/(4*sc)+(pos(end)**2-pos(end-sc)**2)/(4*sc))
  val+=np.maximum.reduce([z*Z-v*NN for z,v in zip(vert,yv)])
 U=S*y-x/2
 if mod(a):
  M0=share(a)*K
  adj=pos(M0-(B2*g*x2+S*y))
  val+=x1*adj*highfee(a)
 else:adj=0
 val+=tri(x,U)-p*(x-y)-(rho-mu*(x2-y))*(x1-x2)+(x1)*fee*pos(f*B*x1+g*B2*x2+S*y+c-K+adj)
 if 32<=a<=44:
  A=f*B*x1;M=g*B2*x2+S*y+c;M0=share(a)*K
  def price2(dk,dm):
   gap=pos(M0-dm-M);return fee*pos(A+M+gap-K+dk)+highfee(a)*gap
  val-=x1*pos(price2(0,0)-price2(.188,.09))
 if 45<=a<=49:
  A=f*B*x1;M=g*B2*x2+S*y+c;M0=share(a)*K
  def price2(dk,dm):
   gap=pos(M0-dm-M);return fee*pos(A+M+gap-K+dk)+highfee(a)*gap
  val-=x1*pos(price2(0,0)-price2(.18,.055))
 if hi(a)>.45:val+=d0/h*(tri(x,U+(d0 if hi(a)>.68 else e1)*h/d0)-tri(x,U))
 val+= (Xc-q)*(Rt/T)**2*pos(x-T)
 val+=(.000114 if a in [9,10] else 0)+c*((1-r)*(y-q)+.0000014-x/2-.20*y)
 for W,A,u,o,rate,b0 in ((f,f,x1,(f*B*x1+g*B2*x2+S*y+c)/f,r-fee-(epsvar if a>=32 else 0),B),(g,(1-B)*g-B*f,x2,B2*x2-B*x1+(S*y+c)/g,r+mu/(g*B2),B2)):
  k,Q=(k1,Q1) if W==f else (k2,Q2)
  gap=E0/(1-k-eta)
  e=o-2*b0*u
  l=o-Q*A/(k*W);b=e-Q*pos(A-2*b0*W)/(k*W)
  width=min(b0,A/(2*W))
  end=b
  z=1-k-eta
  b=l-2*width*(u-Q/k)
  J=np.where(np.minimum(l,b)>=0,l+b,np.maximum(pos(l),pos(b))**2/np.maximum(abs(l-b),1e-16))*width/2
  val+=u*((pos(A)**2-pos(A-2*b0*W)**2)/(4*W)-W*(d+r*u)*b0)
  val+=W/4*(eta*(pos(o)**2-pos(e)**2)+z*(pos(o-gap)**2-pos(e-gap)**2+4*b0*gap*u)+k*(pos(l)**2-pos(end)**2))
  pen=Q*J+Q**2*width**3*(4-3*width/b0)/(48*rate)
  hh=pos(-l*b)/np.maximum((l-b)**2,1e-18)
  AA=Q*abs(l-b)*b0/2;BB=Q**2*b0**3/(4*rate)
  if width==b0:pen-=np.where(AA>BB,BB*hh*hh*pos(1-BB*(1-4*hh)/np.maximum(AA-BB/2,1e-14)),0)
  if W==f and 46<=a<78:
   def mean(l,b):
    return np.where(np.minimum(l,b)>=0,l+b,np.maximum(pos(l),pos(b))**2/np.maximum(abs(l-b),1e-16))/2
   rhs=Q*b0*b0/rate
   def pred(t):
    mid=l+(b-l)*t
    L0=rhs*(t-t*t*.5)**2/2
    R0=rhs*(1-t-(1-t)**2*.5)**2/2
    return np.minimum(prefixbound(l,b,t,width,b0,Q,rate),Q*b0*(t*(mean(l-L0,mid-L0)+L0)+(1-t)*mean(mid+R0,b+R0)))
   high=pred(.77 if a<58 else .74 if a<67 else .70 if a<72 else .62)
   l,b=b,l
   low=pred(.18 if a<51 else .13)
   pen=np.where(x2<=(.77 if a<67 else .87 if a<72 else .94),pred(0),np.where(x2<=(.85 if a<67 else .91 if a<72 else .98),low,np.where(x2>=(1.07 if a<68 else 1.12),high,pen)))
  if W==f and 32<=a<=int(os.getenv("PRE","0"))-1:
   al=float(os.getenv("AL",".45"))
   pen=single(Q,rate,B,k,f,g,S,x2,o-Q*A/(k*W),end,(hi(a)+lo(a))/2,M=4,N=16,H=lambda c,w,est,v:np.clip(.5+al*est/(v*c*(1-c)),0,1))
  if W!=f and (a==32 or 41<=a<78):pen=secondary(l,b,prefpar(a)[0],width,b0,Q,rate,x2,*prefpar(a)[1:])
  val+=W*pen
 return val

M=1.55
A0=.13
T=1.38;Rt=.059;Xc=.97
def tri(x,U):
 b=1+q*x
 w=b+(np.minimum(Xc,x)-q)*(1/T-q)
 return (pos(U)**2-pos(U-2*w*Rt)**2)/(4*w)+pos(U-2*b*Rt)**2/(4*b)
def prefpar(a):
    if a<43:return .48,.65,.45,.37,.32
    if a<46:return .45,.83,.45,.59,.37
    if a<51:return .35,1.05,.27,.77,.37
    if a<56:return .39,1.08,.12,.92,.39
    if a<62:return .38,1.1,0,1.,.38
    if a<68:return .43,1.08,0,1.,.39
    if a<72:return .48,1.,0,1.,.40
    return .52,1.,0,1.,.45
@lru_cache(None)
def approxtab():
 t=np.linspace(0,.09,1500)
 e=np.linspace(0,v2,401)
 th=((v2-e)*(r*q+e)+pos((v2-r*q)/2-e)**2)/(ss*r*(q+e))
 u=((1-r)/r*e*(th+(th-1)*t[:,None])-cold*np.minimum(ltop,lam*(v2-e))).max(axis=-1)
 return t,np.maximum(0,u)
def approximate(a):
 return S*np.interp(a/(1+2*S*np.arange(1,129)/128)**2,*approxtab()).mean()

import ctypes as ct
du=ct.CDLL('./up.so').dual
du.argtypes=[ct.c_double]*12+[ct.c_int]+[ct.c_double]*6
du.restype=ct.c_double
