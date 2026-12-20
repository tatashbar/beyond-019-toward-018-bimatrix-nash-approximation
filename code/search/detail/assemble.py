"""Recreate 32 proposals. Float rounding here never accepts a proof inequality."""
from fractions import Fraction as F
def unpack(z):
 B,A,delta=z[:3]
 return 1+2*A+(1-2*B)*delta,1+2*A-2*B*delta
def conv(z):
 return z[12],z[10],z[3],0,z[4],0,*unpack(z),z[5],z[0],1+2*z[1],z[2],z[4],0,z[6],z[8],z[9]/.24,z[11],z[7]
def read(i,path):
 s=next(l for l in open(path) if l.startswith('row '+str(i)+' '))
 p,rho,k,Q,k2,Q2,f,g,K,B,W,diff,k22,fac,C,sh,C2,mu,ratio=map(float,s.split()[3:])
 return ([B,(W-1)/2,diff,k,k2,K,C,ratio,sh,C2*.24,rho,mu,p])
spec={68:(7,'s-3.5','s3.5'),69:(8,'s-3.5','s3.5'),70:(8,'q-1.5','q1.5'),71:(4,'q-1.5','q1.5'),72:(4,'q-1.5','q.5'),73:(1,'p73','p73')}
def start(i,j):
 n,s,t=spec[i]
 u=(j+.5)/n
 if i==71 or (i==72 and j<3):
  z=read(i,'q'+str(j-1.5).replace('0.','.'))
 elif i==73:z=read(i,'p73')
 else:
  den={'q':4,'s':8}
  x=.5+float(s[1:])/den[s[0]];y=.5+float(t[1:])/den[t[0]];p=(u-x)/(y-x)
  z=[l*(1-p)+r*p for l,r in zip(read(i,s),read(i,t))]
 if i==69:z[12]=max(z[12],.097154)
 if i==72:z[3]-=.00048 if j==3 else .00014
 if i==70:z[6]-=.000065
 return z
def assemble(u,vals):
 p,rho,k,Q,k2,Q2,f,g,K,B,W,diff,k22,fac,C,sh,C2,mu,ratio=vals
 C2*=F('.24')
 b=F(round(B*10**9),10**9)
 f=W+(1-2*b)*diff;g=W-2*b*diff
 k=min(k,F('.39'));k2=min(k,k2)
 return [u,f,g,k,p,rho,mu,0,gain(k),K,C,V,b,ratio,sh,C2,k2,gain(k2)]
r=F(".18630");ss=F(".789");V=F(".075");q=r/(1-r)
def gain(k):return min(q+V,q/(1-V/(ss*k)))
for i in range(68,74):
 n=spec[i][0]
 for j in range(n):
  z=start(i,j)
  if i==72 and j==3:z=read(72,"p723");z[3]-=.00015
  if i==73:z=read(73,"p732");z[3]-=.00005
  lo1=F(open('points').readlines()[i-2].split()[0]);hi1=F(open('points').readlines()[i-1].split()[0])
  u=lo1+(hi1-lo1)*F(j+1,n)
  row=assemble(u,[F(round(float(t)*1e9),10**9) for t in conv(z)])
  print(*row)
