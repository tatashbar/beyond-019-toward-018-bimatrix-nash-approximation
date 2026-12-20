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
def work(i):
 global a,upper,lower,dd
 a=i-1;upper=hi(a);lower=lo(a);mid=(upper+lower)/2;width=(upper-lower)*float(os.getenv("FRAC",1));mid=mid+float(os.getenv("SHIFT2",0))*width;lower=mid-width/2;upper=mid+width/2;dd=cap(lower);cost.cache_clear();maxp.cache_clear()
 start=time.time()
 cuts=np.r_[.77,.85,.87,.91,.94,.98,1.07,1.12,.97,1.]
 if i<=int(os.getenv("SMART","46")):cuts=np.r_[cuts,np.arange(4,33)/16]
 xx=np.unique(np.r_[q,cuts,cuts-.0000001,cuts+.0000001,np.linspace(.54,1.64,117),np.linspace(1.66,L,22),lower,upper])
 grid=np.array([t.ravel() for t in np.meshgrid(xx,xx,[lower,upper])])
 z=np.r_[init(a),[0.,0.,.50,.0,.71,.48,.62,.5]]
 scale=np.array([.025,.012,.03,.006,.014,.03,.0015,.04,.025,.001,.005,.004,.002])
 scale=np.r_[scale,np.tile([.08,.18],4)]
 offset=z.copy()
 lbA=max(0,z[1]-.025);ubA=min(.24,z[1]+.025)
 lbP=z[12]-.004;ubP=z[12]+.004
 if 'CONST' in os.environ:lbP=ubP=float(os.getenv('CONST'))
 if 'A0' in os.environ:lbA=ubA=z[1]
 if 'FIXP' in os.environ:lbP=ubP=z[12]
 if "ASCH" in os.environ:lbA=ubA={46:.0145,47:.0178,48:.0208,49:.0243,50:.0290,51:.0341,52:.0380,53:.0426,54:.0475,55:.0524,56:.0573,57:.0608}[i]
 if 'LOCK' in os.environ:
  lbA=init(a-1)[1]+.00001;ubA=init(a+1)[1]-.00001
  lbP=init(a+1)[-1];ubP=init(a-1)[-1]
 if "AS" in os.environ:lbA=max(lbA,float(os.getenv("ALOW",0)));ubA=min(ubA,float(os.getenv("AHIGH",1)))
 lbP=max(lbP,float(os.getenv('PMIN',-1)));ubP=min(ubP,float(os.getenv('PMAX',1)))
 if 'SCHED' in os.environ:
  pval=min(.09847,max(.09535,.09853-.046*(mid-1.126)));lbP=ubP=round(pval,8)
 bounds=[(.175,.345),(lbA,ubA),(.0,.56),(.343,kc),(.32,.39),(.76,1.66),(.003,.018),(.15,.78),(.41,.7),(.00012,.012),(.033,.092),(0,.034),(lbP,ubP)]
 if 'CTR' in os.environ:bounds+= [(-.40,1.20),(-1.2,1.2)]*4
 else:bounds+=[(x,x) for x in z[13:]]
 bounds=[((lo-v)/s,(hi-v)/s) for (lo,hi),v,s in zip(bounds,offset,scale)]
 subset=set()
 best,bestz=1e6,z.copy()
 for step in range(int(os.getenv('STEPS',8))):
  prior=vals(z,grid);j=prior.argmax()
  if step==0:print('initial',i,int(prior[j]*1e6),int(cost(660,*z[:10])*1e6),maxp(z[1]),np.round(grid[:,j],5),flush=True)
  for mask in (grid[1]<1.,grid[1]>=1.,grid[0]<1.,grid[0]>=1.):
   subset.update(np.argpartition(np.where(mask,prior,-np.inf),-6)[-6:])
  if step==0:
   for u in (.68,.82,.925,1.,1.15,1.275,1.46):
    for w in (.65,.825,.92,1.,1.22,1.37,1.5):
     j=np.argmin((grid[0]-u)**2+(grid[1]-w)**2)
     subset.update([j,j+1])
  sub=grid[:,sorted(subset)]
  def cons(u):
   zz=offset+u[:-1]*scale
   return np.r_[u[-1]-1e4*vals(zz,sub),1e4*(maxp(zz[1])-zz[12]),1e3*(zz[3]-zz[4]),1e3*(1-gain0(zz[4])/zz[4]*(zz[3]/r-1)),1e3*(gain0(zz[3])/zz[3]-.77),-1e4*(cost(25 if step<2 else 58,*zz[:10])+float(os.getenv('SLACK','.000022')))]
  u0=np.r_[(z-offset)/scale,1e4*prior.max()]
  sol=minimize(lambda v:v[-1],u0,method='SLSQP',bounds=bounds+[(-15,20)],constraints=[dict(type='ineq',fun=cons)],options={'ftol':1e-6,'maxiter':int(os.getenv('ITERS',15)),'eps':3e-6})
  z=offset+sol.x[:-1]*scale
  v=vals(z,grid);C=cost(470,*z[:10]);excess=z[12]-maxp(z[1])
  j=v.argmax()
  if 'VER' in os.environ:print('step',i,step,sol.nit,int(sol.success),*np.round(np.array([sol.fun/1e4,v[j],C,excess])*1e6,1),np.round(grid[:,j],4),np.round(z,6),round(time.time()-start,2),flush=True)
  score=max(v[j],(C+8e-6)*20,excess)
  if best>score:
   best=score;bestz=z.copy()
  if abs(prior.max()-v[j])<.00000045 and step>=2 and C<-.000008: break
  if v[j]<-.000035 and C<-.000014:break
 z=bestz
 print('sol',i,*[round(v*1e6,3) for v in [vals(z,grid).max(),cost(950,*z[:10]),z[12]-maxp(z[1])]],round(time.time()-start,3),flush=True)
 print('center',i,*np.round(z[13:],6),flush=True)
 print('row',i,round(best,9),*np.round(conv(z),9),flush=True)
for i in sys.argv[1].split(','):work(int(i))
