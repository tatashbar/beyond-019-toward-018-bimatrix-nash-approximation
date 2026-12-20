from calc import *
cols=[];pars=[];ub=[];aa=[];bounds=[];N=83
for a in range(N):
 u,f,g,kk,p,rho,mu,om,_,_,_,V,B=data[a]
 k,billpass=findk(a,f,g,B)
 if billpass>-1e-6:print("warning price",a+1,k,billpass)
 Q,K,fee=spec(a,k,f,g,B)
 l=lo(a);u=hi(a)
 xx=np.unique(np.r_[.77,.770001,.92,.920001,1.119999,1.12,.899999,.90,.900001,1.149999,1.15,1.150001,np.linspace(q,1.73,86),np.linspace(1.76,L,25),np.linspace(max(q,l-.27),min(u+.27,2),22),l,u])
 if a in (9,10,11,12,13): xx=np.unique(np.r_[xx,np.linspace(.44,.75,100)])
 if 46<=a<=70: xx=np.unique(np.r_[xx,np.linspace(.70,.94,60),np.linspace(1.16,1.45,51)])
 x1,x2,y=[t.ravel() for t in np.meshgrid(xx,xx,[l,u])]
 delta=pos(.5-f*B-g*(.5-B));raw=.5-f*B-g*(.5-B)
 b=scalar(a,x1,x2,y,f,g,B,k,Q,K,fee,V,-delta*(m-.5),0,mu)
 A=np.c_[y-2*(B*x1+(.5-B)*x2),x2-x1,(x1-x2)*(x2-y)]
 cols.append([k,delta,A,b,mu])
 pars.extend([p+delta*(m-.5),rho,0])
 bounds.extend([((m-.5)*delta,.24),(.0,.17),(-min(mu,.0015),.002)])
 if a:
  row=np.zeros(4*N+1);row[3*a-3]=-1;row[3*a]=1
  aa.append(row);ub.append(0.)
  if a in [11,32]:aa.append(-row);ub.append(0.)
 if raw<-1e-12:
  for j,gg,ex in [(32,.83,0),(12,.45,cap(u)),(24,.68,pos(cap(u)-e1))]:
   row=np.zeros(4*N+1);row[3*a]=1;row[3*j]=-1
   aa.append(row);ub.append(S*(r*(l-gg)-l/(l-gg)*(ex+cost0(V,0)-cost0(V,-raw)))-.000002)
pars=np.r_[pars,np.zeros(N+1)]
bounds.extend([(-.0007 if i<72 else -.003,0) for i in range(N)]+[(None,None)])
for it in range(44):
 high=[];gaps=[]
 for a,(k,delta,A,b,mu) in enumerate(cols):
  e=b+A@pars[3*a:3*a+3]
  ad=.0002*(a>=71)+.0015*(a>=76)
  e+=ad
  high.append(e.max())
  gaps.append(e.max()-pars[-1]-pars[3*N+a])
  if it and gaps[-1]<.00000018:continue
  for j in np.argpartition(e,-3)[-3:]:
   row=np.zeros(4*N+1); row[3*a:3*a+3]=A[j];row[-1]=row[3*N+a]=-1
   aa.append(row);ub.append(-b[j]-ad)
 if it>0 and max(gaps)<.0000002:break
 res=linprog(np.r_[np.zeros(3*N),np.ones(N)*.0007,1],A_ub=sparse.csr_matrix(aa),b_ub=ub,bounds=bounds,options={'primal_feasibility_tolerance':1e-9})
 if not res.success:raise ValueError(res.message)
 pars=res.x
print(sys.argv[1],it,"score",round(max(high)*1e6,2),"lower",round(pars[-1]*1e6,2),"active",np.argsort(high)[-5:]+1,flush=True)
out=[]
rn=lambda x:F(round(x*10**8),10**8)
for a,(k,delta,A,b,mu) in enumerate(cols):
 u,f,g,_,_,_,_,om,_,_,fee,V,B=lines[a]
 pp,rho,nu=map(rn,[pars[3*a],pars[3*a+1],pars[3*a+2]+mu])
 pp-=max(0,F(1,2)-f*B-g*(F(1,2)-B))*(F(1,2)-G)
 k=rn(k)
 K=rn(spec(a,float(k),float(f),float(g),float(B))[1])
 Q=min(lines[a][8],Q0) if a<11 else min(Q0+V,Q0/(1-V/(k*sg)))
 out.append(' '.join(map(str,[u,f,g,k,pp,rho,nu,om,Q,K,fee,V,B])))
Path('test'+sys.argv[1]+'.txt').write_text('\n'.join(out)+'\n')
print(sys.argv[1],np.round(np.array(high)*1e6).astype(int).tolist(),flush=True)
