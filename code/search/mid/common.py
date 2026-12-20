import numpy as np
def common(m,a,b,Q,rate,B,k,x2,g,f):
 M=int(__import__('os').getenv("M","4"))
 N=16
 L=2.03125
 alpha=float(__import__('os').getenv("ALPHA",".35"))
 V=Q*B*B/rate
 s=Q/k
 w0=np.minimum(L,(np.floor(x2*N)+.5)/N)
 start=(B+g*(.5-B)/f)*w0+m.S*(m.hi+m.lo)/2/f
 total=0
 for j in range(M):
  c=(j+.5)/M
  D=start-s-2*c*B*(w0-s)
  den=V*c*(1-c)
  h=np.clip(alpha*D/den+.5,0,1)
  X=V/2*(c*c+(1-2*c)*(j/M))
  Y=V/2*(c*c+(1-2*c)*((j+1)/M))
  A=a+(b-a)*(j/M)+(1-2*h)*X
  C=a+(b-a)*((j+1)/M)+(1-2*h)*Y
  total+=h*h*(X+Y)+np.where(np.minimum(A,C)>=0,A+C,np.maximum(np.maximum(A,C),0)**2/np.maximum(abs(A-C),1e-18))
 return Q*B*total/(2*M)
