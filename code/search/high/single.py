import numpy as np
def single(Q,rate,B,k,f,g,S,x2,l,b,ym,M=8,N=16,H=None):
 '''Numerical replacement for first-head supremum term, normalized before multiplying by f.'''
 v=Q*B*B/rate; s=Q/k;z=0.
 w0=np.minimum((np.ceil(x2*N)-.5)/N,2.03125)
 for j in range(M):
  c=(j+.5)/M
  est=(B+g*(.5-B)/f)*w0+S*ym/f-s+2*c*B*(s-w0)
  h=np.clip(.5+est/(v*c*(1-c)),0,1) if H is None else H(c,w0,est,v)
  a0=.5*v*(c*c+(1-2*c)*j/M);a1=.5*v*(c*c+(1-2*c)*(j+1)/M)
  y0=l+(b-l)*j/M+(1-2*h)*a0
  y1=l+(b-l)*(j+1)/M+(1-2*h)*a1
  z+=h*h*(a0+a1)+np.where(np.minimum(y0,y1)>=0,y0+y1,np.maximum(0.,np.maximum(y0,y1))**2/np.maximum(abs(y1-y0),1e-20))
 return Q*B*z/(2*M)
