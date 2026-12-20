import sys,os,ctypes as ct
from dataclasses import astuple
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from collections import namedtuple
Line=namedtuple("Line","u f g k p rho nu omega Q K fee v b ratio share extra k2 Q2")
Line.raw=property(lambda row:F(".5")-row.f*row.b-row.g*(F(".5")-row.b))
dual=ct.CDLL(os.getenv('PRICE','./px.so')).dual
dual.argtypes=[ct.c_double]*12+[ct.c_int]+[ct.c_double]*6
dual.restype=ct.c_double
base=[Line(*map(F,z.split())) for z in Path('seed.txt').read_text().splitlines()]
pos=lambda x:np.maximum(x,0)
def tri(x,U,q):
 aa=1+q*x
 bb=aa+(np.minimum(x,.97)-q)*(1/1.38-q)
 return (pos(U)**2-pos(U-2*bb*.059)**2)/(4*bb)+pos(U-2*aa*.059)**2/(4*aa)
class Model:
 def __init__(self,i,r,gender=0):
  self.R=F(r)
  self.r=r=float(self.R)
  self.q=q=r/(1-r)
  self.S=.25/.2617-.5
  self.D=r*(1+.2617)
  self.i=i
  self.lo=lo=float(base[i-1].u) if i else .62998
  self.hi=hi=float(base[i].u)
  self.activate(*map(float,os.getenv("TERMS",".045 .66 .187 .0033 .73 .35 .009 .024").split()))

  self.cap=min(.023,r*(lo-.45)**2/lo,.013+r*max(0,lo-.68)**2/lo)
  row=base[i]
  intercept=float(row.p+max(0,row.raw)*F('.2383'))
  self.p=max(intercept,float(os.getenv("P1","0")))
  if i==10:self.p=float(os.getenv("P2",".104"))
  self.initial=np.array(list(map(float,[row.f,row.g,row.k,row.rho,row.nu,row.K,row.fee,row.b,row.share,row.extra,row.k2,row.ratio])))
  self.initial[2]-=max(.00002,(.1864-r)*1.2);self.initial[10]=min(self.initial[2]-.000001,self.initial[10])
  if "SEED" in os.environ:
   z=list(map(float,map(F,Path(os.getenv("SEED")).read_text().splitlines()[i].split())))
   self.initial=np.array([z[j] for j in [1,2,3,5,6,9,10,12,14,15,16,13]])
  vals=np.unique(np.r_[q,np.linspace(.315,1.55,119),np.linspace(1.55,1/q,20),np.linspace(lo-.25,hi+.25,52)])
  self.grid=np.array([x.ravel() for x in np.meshgrid(vals,vals,[lo,hi])])
 def activate(self,v,sig,lam,top,co,spl,eps,on):
  self.terms=(v,sig,lam,top,co,spl,eps,on)
  q,r=self.q,self.r
  e=np.linspace(0,v,1201)
  th=((v-e)*(r*q+e)+pos(.5*(v-r*q)-e)**2)/(sig*r*(q+e))
  self.E0=np.max(e*th/q)+1e-9
  self.Epay=np.max(e*th/q-co*np.minimum(top,lam*(v-e)))+1e-9
  self.eta=th[0]
 def Q(self,k):
  v,sig,*_=self.terms
  return min(self.q+v,self.q/(1-v/(k*sig)))
 def cost(self,x,n=150):
  f,g,k,rho,mu,K,C,b,share,extra,k2,ratio=x
  q=self.Q(k)
  return dual(self.r,.2617,f,g,k,q,K,C,b,self.cap*65/23,self.cap,self.hi,n,ratio,share,extra,k2,self.Q(k2),.051)
 def vals(self,z,grid):
  u,w,y=grid
  r,q,d,S=self.r,self.q,self.D,self.S
  f,g,k,rho,mu,K,C,b1,share,extra,k2,ratio=z
  Q=self.Q(k)
  b2=.5-b1
  x=2*(b1*u+b2*w)
  ans=(self.Epay*S-S*(d+r*y))*y-self.p*(x-y)+.2383*(.5-b1*f-b2*g)*x
  U=S*y-x/2
  ans+=.042/.065*tri(x,U,q)+.023/.065*tri(x,U+(.065 if self.hi>.68 else .013*.065/.023),q)
  ans+=(.97-q)*(.059/1.38)**2*pos(x-1.38)
  ans+=-(rho-mu*(w-y))*(u-w)
  M=g*b2*w+S*y
  add=pos(share*K-M)
  ans+=u*(C*pos(f*b1*u+M+add-K)+extra*add)
  o1=(f*b1*u+M)/f;o2=M/g-b1*u
  a=(1-b1)*g-b1*f
  v,sig,lam,top,co,spl,eps,on=self.terms
  Hmax=min(1,2*b1/spl)
  Hmass=b1-spl*(2*Hmax-Hmax**2)/4
  Hvar=b1-spl*(Hmax-Hmax**3/3)/2-Hmass**2/b1
  discarded=pos(b1*u-(o1-on)/2)
  kept=np.minimum(b2*w,(o2-on)/2)
  c1=f*(Hmass*u-Hmax*discarded-top*Hvar/(4*eps))
  c2=min(g,(g-a)/spl)*kept
  ans+=top*pos(co*S*y-c1-c2)
  for W,A,j,o,rate,B in [(f,f,u,o1,r-C-eps,b1),(g,a,w,o2,r+mu/(g*b2),b2)]:
   k=k2 if W==g and B==b2 else k;Q=self.Q(k)
   gap=self.E0/(1-k-self.eta)
   e=o-2*B*j
   l=o-Q*A/(k*W);end=e-Q*max(A-2*B*W,0)/(k*W)
   width=min(B,A/(2*W))
   xt=1-k-self.eta
   b=l-2*width*(j-Q/k)
   J=np.where(np.minimum(l,b)>=0,l+b,np.maximum(pos(l),pos(b))**2/np.maximum(abs(l-b),1e-16))*width/2
   ans+=j*((max(A,0)**2-max(A-2*B*W,0)**2)/(4*W)-W*(d+r*j)*B)
   ans+=W/4*(self.eta*(pos(o)**2-pos(e)**2)+xt*(pos(o-gap)**2-pos(e-gap)**2+4*B*gap*j)+k*(pos(l)**2-pos(end)**2))
   pen=Q*J+Q**2*width**3*(4-3*width/B)/(48*rate)
   hh=pos(-l*b)/np.maximum((l-b)**2,1e-18)
   AA=Q*abs(l-b)*B/2;BB=Q**2*B**3/(4*rate)
   if width==B:pen-=np.where(AA>BB,BB*hh*hh*pos(1-BB*(1-4*hh)/np.maximum(AA-BB/2,1e-14)),0)
   if W==g and B==b2 and "FORECAST" in os.environ:
    from pre2 import secondary
    pen=secondary(l,b,.48,width,B,Q,rate,w,.65,.45,.37,.32)
   if W==f and B==b1 and "COMMON" in os.environ:
    from common import common
    pen=common(self,l,b,Q,rate,B,k,w,g,f)
   ans+=W*pen
  return ans
 def report(self,z=None):
  if z is None:z=self.initial
  val=self.vals(z,self.grid);i=np.argmax(val)
  return np.rint(np.r_[val[i],self.cost(z,500)]*1e6),self.grid[:,i]
 def output(self,x,decrement=0.):
  f,g,k,rho,mu,K,C,b,share,extra,k2,ratio=[F(round(v*1e9),10**9) for v in x]
  k-=F(round(decrement*1e9),10**9)
  g=min(g,(F('.5')-f*b)/(F('.5')-b))
  p=F(str(self.p))-F('.2383')*(F('.5')-f*b-g*(F('.5')-b))
  q=self.R/(1-self.R)
  V,sigma=map(lambda a:F(str(a)),self.terms[:2])
  Q=min(q+V,q/(1-V/(k*sigma)))
  k2=min(k,k2);Q2=min(q+V,q/(1-V/(k2*sigma)))
  return ' '.join(map(str,[base[self.i].u,f,g,k,p,rho,mu,0,Q,K,C,V,b,ratio,share,extra,k2,Q2]))
if __name__=='__main__':
 for i in range(11):
  model=Model(i,sys.argv[1])
  print(i+1,*model.report(),flush=True)

