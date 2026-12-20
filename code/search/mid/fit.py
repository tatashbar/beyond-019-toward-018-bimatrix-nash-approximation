from model import *
def fit(m,verbose=0):
 z=m.initial.copy()
 offset=z.copy()
 scaling=np.array([.05,.05,.01,.01,.01,.07,.003,.04,.075,.003,.02,.06])

 free=int(os.environ.get("FREE",0))
 bounds=[(.80,1.25),(.75,1.20),(.340,float(os.getenv("KCAP",".41699"))),(.01,.1),(.0,.035),(.57,1.04),(.002,.012),(.18,.42),(.32,.9),(.0001,.018),(.32,.417),(.2,.9)]
 bounds=[((lo-v)/a,(hi-v)/a) for (lo,hi),v,a in zip(bounds,offset,scaling)]
 size=len(m.grid[0])
 subset=set()
 best,bestz=1e6,z
 for step in range(9):
  prior=m.vals(z,m.grid)
  costnow=m.cost(z,500)
  for mask in [m.grid[0]<m.lo,m.grid[0]>=m.lo]:
   subset.update(np.argpartition(np.where(mask,prior,-np.inf),-8)[-8:])
  subset.update(np.argpartition(prior,-7)[-7:])
  if step==0:
   for u,w in [(u,w) for u in (.4,.61,.8,1.00,1.25) for w in (.45,.7,.925,1.15,1.4)]:
    subset.add(np.argmin((u-m.grid[0])**2+(w-m.grid[1])**2));subset.add(np.argmin((u-m.grid[0])**2+(w-m.grid[1])**2)+1)
  grid=m.grid[:,sorted(subset)]
  def cons(u):
   x=offset+u[:-1]*scaling
   f,g,k,rho,mu,K,C,b,share,extra,k2,ratio=x
   return np.r_[u[-1]-10000*m.vals(x,grid),1e3*(.5-b*f-(.5-b)*g),1e3*(k-k2),1e3*(1-(k/m.r-1)*m.Q(k2)/k2)-.001,-1e4*(m.cost(x,30 if step<2 else 61)+float(os.getenv("MARGIN",".000022")))]
  u0=np.r_[(z-offset)/scaling,10000*prior.max()]
  sol=minimize(lambda v:v[-1],u0,method='SLSQP',bounds=bounds+[(-5,12)],constraints=[dict(type='ineq',fun=cons)],options={'ftol':1e-6,'maxiter':15,'eps':2e-6})
  z=offset+sol.x[:-1]*scaling
  raw=.5-z[7]*z[0]-(.5-z[7])*z[1]
  if raw<0:z[1]+=raw/(.5-z[7])
  val=m.vals(z,m.grid)
  newcost=m.cost(z,600)
  if verbose:print(m.i+1,step,sol.success,*np.round(np.array([prior.max(),costnow,sol.fun/1e4,val.max(),newcost])*1e6),np.round(z,6),flush=True)
  score=max(val.max(),newcost)
  if best>score:best=score;bestz=z.copy()
  if val.max()<-.000030 and newcost<-.000007:break
  if abs(prior.max()-val.max())<.0000003 and step>=2:break
 return bestz,best
if __name__=='__main__':
 for i in (list(map(int,sys.argv[2:])) or list(range(1,12))):
  m=Model(i-1,sys.argv[1]);z,score=fit(m,int(os.getenv('VER','0')))
  print('solution',i,round(score*1e6,4),*np.round(z,9),flush=True)
  print('row',i,m.output(z),flush=True)

