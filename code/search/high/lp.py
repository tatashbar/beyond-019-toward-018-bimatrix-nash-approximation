from two import *

from scipy.optimize import minimize
import time
base=[list(map(float,map(F,z.split()[:18]))) for z in open('points')]
PT=float(os.getenv('PT','.104'));PT2=float(os.getenv('PT2','.104'))
V=v2
P0=float(os.getenv('P0','.1119'))
e0=newcost(V,0)
kc=float(os.getenv('KCAP','.390'))
def unpack(z):
 B,A,delta,k,k2,K,C,ratio,sh,C2,rho,mu,p=z[:13]
 f=1+2*A+(1-2*B)*delta;g=1+2*A-2*B*delta
 return f,g
def gain0(k):return min(q+V,q/(1-V/(k*ss)))
def conv(z): return z[12],z[10],z[3],gain0(z[3]),z[4],gain0(z[4]),*unpack(z),z[5],z[0],1+2*z[1],z[2],z[4],(z[5]-S*upper)/(.5+z[1]),z[6],z[8],z[9]/.24,z[11],z[7]
def init(a):
 u,f,g,k,p,rho,mu,_,_,K,C,_,B,ratio,sh,C2,k2,Q2=base[a]
 return np.array([B,f*B+g*(.5-B)-.5,f-g,min(k,kc),k2,K,C,ratio,sh,C2,rho,mu,p])
@lru_cache(None)
def maxp(A):
 if A<=0:return PT
 seq=np.linspace(4*ga**2,1,33)
 e=np.linspace(0,V,501)
 t=A*seq[1:,None]
 th=((V-e)*(r*q+e)+pos((V-r*q)/2-e)**2)/(ss*r*(q+e))
 losses=e0-np.maximum(0,((1-r)/r*e*((1+t)*th-t)-cold*np.minimum(ltop,lam*(V-e))).max(axis=1))
 weights=.4+.6*S*seq[:-1]/(.5-ga)
 h0=P0+S*(r*(lower-.45)-lower/(lower-.45)*max((seq[1:]*cap(upper)+losses)/weights))
 h1=PT2+S*(r*(lower-.68)-lower/(lower-.68)*max((seq[1:]*max(0,cap(upper)-e1)+losses)/weights))
 h2=PT+S*(r*(lower-.823)-lower/(lower-.823)*max(losses/weights))
 return min(h0,h1,h2,PT)-.000005
def vals(z,grid):
 B,A,delta,k,k2,K,C,ratio,sh,C2,rho,mu,p=z[:13]
 f,g=unpack(z)
 
 highspec[a]=[k2,sh,C2,ratio]
 return scalar(a,*grid,f,g,B,k,gain0(k),k2,gain0(k2),K,C,V,p,rho,mu)
@lru_cache(None)
def cost(N,*inputs):
 B,A,delta,k,k2,K,C,ratio,sh,C2=inputs
 f,g=unpack(np.r_[inputs,0,0,0])
 def calc(dk,dm):return du(r,ga,f,g,k,gain0(k),K-dk,C,B,h*dd/d0,dd,upper,N,ratio,(sh*K-dm)/(K-dk),C2,k2,gain0(k2),lower)
 x=calc(0,0)
 if a<50:x=max(x,calc(.18,.055) if a>=45 else calc(.188,.09))
 return x
pmax=float(os.getenv("PMAX",".10085"));pmin=float(os.getenv("PMIN",".09824402"))
rows=[]
for i in range(46,68):
 a=i-1;upper=hi(a);lower=lo(a);dd=cap(lower);cost.cache_clear();maxp.cache_clear()
 cuts=np.r_[.77,.85,.87,.91,.94,.98,1.07,1.12,.97,1.]
 if i<=46:cuts=np.r_[cuts,np.arange(4,33)/16]
 xx=np.unique(np.r_[q,cuts,cuts-.0000001,cuts+.0000001,np.linspace(.54,1.64,117),np.linspace(1.66,L,22),lower,upper])
 grid=np.array([t.ravel() for t in np.meshgrid(xx,xx,[lower,upper])])
 z=init(a)
 for _ in range(4):
  C=cost(325,*z[:10]);delt=(C+1.25e-5)*8.15
  if C<-1.1e-5:break
  z[3]-=max(delt,.00004);z[4]=min(z[3],z[4])
 v=vals(z,grid);x1,x2,y=grid
 A=np.c_[y-2*(z[0]*x1+(.5-z[0])*x2),x2-x1]
 rows.append((v,A,z,grid))
 print('in',i,round(v.max()*1e6,1),round(C*1e6,1),np.round(grid[:,v.argmax()],3),round((maxp(z[1])-z[-1])*1e6,1),flush=True)
N=len(rows)
def run(pmax,pmin):
 global upper
 bounds=[];aa=[];ub=[];pars=[]
 for i,(b,A,z,grid) in enumerate(rows):
  low=pmin-z[12];high=pmax-z[12]
  pars.extend([0,0])
  bounds.extend([(low,high),(-.004,.004)])
  if i:
   row=np.zeros(3*N+1);row[2*i-2]=-1;row[2*i]=1
   aa.append(row);ub.append(rows[i-1][2][12]-z[12])
 pars=np.r_[pars,np.zeros(N+1)]
 bounds.extend([(-.0006,0)]*N+[(None,None)])
 for it in range(44):
  high=[];gaps=[]
  for i,(b,A,z,grid) in enumerate(rows):
   e=b+A@pars[2*i:2*i+2]
   high.append(e.max())
   gaps.append(e.max()-pars[-1]-pars[2*N+i])
   if it and gaps[-1]<.00000018:continue
   for j in np.argpartition(e,-3)[-3:]:
    row=np.zeros(3*N+1);row[2*i:2*i+2]=A[j];row[-1]=row[2*N+i]=-1
    aa.append(row);ub.append(-b[j])
  if it>0 and max(gaps)<.0000002:break
  res=linprog(np.r_[np.zeros(2*N),np.ones(N)*.005,1],A_ub=np.array(aa),b_ub=np.array(ub),bounds=bounds,options={'primal_feasibility_tolerance':1e-9})
  if not res.success:raise ValueError(res.message)
  pars=res.x
 for i,(b,A,z,grid) in enumerate(rows):
  upper=hi(i+45);z=z.copy();z[12]+=pars[2*i];z[10]+=pars[2*i+1]
  print('row',i+46,round(high[i]*1e6,2),*np.round(conv(z),9))
run(pmax,pmin)

