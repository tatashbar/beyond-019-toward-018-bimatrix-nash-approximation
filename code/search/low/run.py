import os
from fractions import Fraction as F
import ctypes, numpy as np
from scipy.optimize import minimize
from numpy.ctypeslib import ndpointer as ndp
lib=ctypes.CDLL(os.getenv('LIB','./l.so'))
for func in (lib.price,lib.vec):
 func.argtypes=[ndp(np.float64),ndp(np.float64),ctypes.c_int,ndp(np.float64),ndp(np.float64)]
 func.restype=None
def vec(a,t,pts):
 pts=np.ascontiguousarray(pts,float)
 res=np.empty(len(pts))
 lib.vec(a,t,len(pts),pts,res)
 return res
def price(a,t,px):
 px=np.ascontiguousarray(px,float)
 res=np.empty(len(px))
 lib.price(a,t,len(px),px,res)
 return res
def param(i,r=.18673,lo=None,hi=None,M=4,N=0,bate=.2,fee=None):
 top,f,g,k,p,rho,cov,w,Q,K,C,V,B,eps,sl,*_=map(F,lines[i-1].split())
 a=np.array([f,g,k,p+F('.2383')*(F('.5')-B*f-(F('.5')-B)*g),rho,cov,K,C,B,eps,sl,k,eps,sl],float)
 lo=lo if lo else r/(1-r) if i==1 else .44998 if i==19 else float(F(lines[i-2].split()[0]))
 hi=hi if hi else float(top)
 ref=.835 if i<19 else .51
 chi=next((.02/2**n for n,d in enumerate((.29,.33,.37,.41,.435,.445)) if hi<=d),0)
 fee=(0 if hi<=.37 or hi>.445 else 9e-6 if hi<=.41 else 42e-6 if hi<=.435 else 28e-6) if fee==None else fee
 t=np.array([r,.2617,lo,hi,chi,fee,bate,V,ref,M,N,1.],float)
 return a,t
lines=open("seed.txt").read().splitlines()
def grids(t):
 r=t[0];q=r/(1-r)
 u=np.r_[q,np.linspace(.25,.8,31),np.linspace(.81,1.2,8),np.linspace(1.225,1.6,5),2.,3.,1/q]
 pts=[]
 for j in range(int(q*16),25):
  left=max(q,j/16);right=(j+1)/16
  for w in [left,(left+right)/2,right]:
   for y in t[2:4]:pts.extend((u0,w,y,(j+.5)/16) for u0 in u)
 return np.array(pts)
def maxima(a,t,grid):
 val=vec(a,t,grid)
 order=np.argsort(-val)
 pts=[]
 for x in order:
  u,w,y,w0=grid[x]
  if all(abs(u-z[0])+abs(w-z[1])>.03 or y!=z[2] or w0!=z[3] for z in pts):pts.append(grid[x])
  if len(pts)>=16 or val[x]<val[order[0]]-.0003:break
 pts=np.array(pts)
 q=t[0]/(1-t[0])
 for step in [.014,.008,.004,.002,.001,.0005,.00025,.000125,.0000625]:
  dat=pts[None,:,:]+step*np.array([[x,y,0,0]for x in [-1,0,1] for y in [-1,0,1]])[:,None,:]
  dat[:,:,0]=np.maximum(q,dat[:,:,0]);dat[:,:,1]=np.maximum(q,np.clip(dat[:,:,1],pts[:,3]-1/32,pts[:,3]+1/32))
  val=vec(a,t,dat.reshape((-1,4))).reshape((9,-1))
  pts=dat[val.argmax(axis=0),np.arange(len(pts))]
 val=vec(a,t,pts)
 order=np.argsort(-val)
 best=[]
 for j in order:
  if all(abs(pts[j]-z).sum()>.001 for z in best):best.append(pts[j])
 return np.array(best),val[order[0]]
def prices(a,t,N=60):
 lo=t[0]/(1-t[0]);hi=max(a[2]+a[9],a[11]+a[12])/t[0]-1;px=np.linspace(lo,hi,N)
 val=price(a,t,px);inds=np.argsort(-val)[:4]
 for dr in [1/2,1/4,1/8,1/16,1/32,1/64,1/128,1/256,1/512]:
  px=np.unique(np.clip((px[inds,None]+np.array([-dr,0,dr])*(hi-lo)/(N-1)).ravel(),lo,hi))
  val=price(a,t,px);inds=np.argsort(-val)[:4]
 return px[inds[0]],val[inds[0]]
if __name__=='__main__':
 for i in range(1,40):
  a,t=param(i)
  for j,r in enumerate((.18673,.18599)):
   t[0]=r
   t[9]=4 if not j else 8
   t[10]=0 if not j else 4
   px,pv=prices(a,t);pts,mx=maxima(a,t,grids(t))
   if not j: print('%2d %7.2f %7.2f'%(i,1e6*mx,1e6*pv),end='  ')
   else: print('%7.2f %7.2f %.3f'%(1e6*mx,1e6*pv,px),np.round(pts[0],4))
def optimize(a,t,sav=40.e-6,pr=.0,show=False,iterations=10):
 grid=grids(t);pt,mx=maxima(a,t,grid)
 px,pv=prices(a,t)
 pp=np.unique(np.r_[px,np.array([.8,1.,1.12,1.22,1.32,1.45,1.6])*(a[2]/.475)**1.5])
 scale=np.array([.04,.04,.02,.003,.006,.004,.04,.003,.04,.03,.05,.035,.07,.05,.001])
 x0=np.r_[a,mx+.00006]
 u=np.r_[q0:=t[0]/(1-t[0]),.33,.45,.5,.57,.62,.68,.8]
 v=np.r_[q0,.375,.44,.53,.65,.72]
 pt=np.vstack([pt,np.array([(x,y,t[3],(np.floor(16*y)+.5)/16)for x in u for y in v])])
 lo=np.array([.55,.60,.29,a[3]-pr,.010,.0,.15,.001,.15,.001,.1,.3,.001,.1,-.01])
 hi=np.array([1.1,1.18,.76,a[3]+pr,.08,.1,.85,.04,.44,.2,.499,.8,.3,.499,.01])
 r=t[0];q=r/(1-r);V=t[7];ref=t[8]
 best=(1.,a)
 for i in range(iterations):
  def c(x):
   d=x0+scale*x
   f,g,k,p,rho,cov,K,C,B,eps,sl,k2,eps2,sl2,v=d
   return np.r_[(v-vec(d,t,pt))*1e3,(-sav-price(d,t,pp))*1e3,(.5-B*f-(.5-B)*g-1e-8)*100,(g-f-1e-8)*100,(q-(k+eps)*sl-1e-8)*100,(min(q+V,q/(1-V/(k*ref)))/k-sl-.00001)*100,(float(os.getenv("KC",r*(q+V)/(r*q+V)))-k-eps-.00001)*100,(q-(k2+eps2)*sl2-1e-8)*100,(min(q+V,q/(1-V/(k2*ref)))/k2-sl2-.0001)*100,(r*(q+V)/(r*q+V)-k2-eps2-.00001)*100]
  res=minimize(lambda x:x[-1]+(x[:-1]@x[:-1])*.002,np.zeros(15),jac=lambda x:np.r_[x[:-1]*.004,1.],bounds=list(zip((lo-x0)/scale,(hi-x0)/scale)),constraints=[dict(type='ineq',fun=c)],method='SLSQP',options=dict(ftol=1e-8,maxiter=18,eps=1e-6))
  x0=x0+res.x*scale
  pnew,mx=maxima(x0,t,grid)
  ppnew,pv=prices(x0,t)
  if show:print(i,res.nit,res.message[:8],np.round(x0*1e6).astype(int),np.round(pnew[0],5),round(mx*1e6,3),round(pv*1e6,3),round(ppnew,4),flush=True)
  if pv<=-sav+5e-6 and mx<best[0] and min(c(np.zeros(15))[-8:])>=-1e-7:best=mx,x0[:-1].copy()
  if pv<=-sav+1e-6 and (mx-x0[-1]<1e-6 or (mx< -40e-6 and not show)):break
  pt=np.vstack([pnew,pt[:90]])
  pp=np.unique(np.r_[pp,ppnew]);pp=pp[price(x0,t,pp)>-sav-0.00024]
 return best
