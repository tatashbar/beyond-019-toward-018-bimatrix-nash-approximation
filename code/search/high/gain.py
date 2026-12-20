import numpy as np
def boost(x,o,B,sg,H,E,T,q):
 pos=lambda z:np.maximum(0,z)
 top=min(1,2*B/H);M=B-H*(2*top-top*top)/4
 V=B-H*(top-top**3/3)/2-M**2/B
 best=M*x-T*V/(4*E)
 k=1.5/H
 for a in [.04,.065,.09,.12,.15,.175]:
  if a>=B or 2*a>=H:continue
  a0=sg+(1-max(0,2*(1/H-k*(q-sg)))*a)/k
  O=np.minimum(o,a0)-1e-12
  J=M-a*a/H
  mh=J/(B-a)
  D=a*(1-a/B)
  base=V+M*M/B-4*a**3/(3*H**2)-J*mh
  cm=(1/H+k*sg)*a+k*(O-sg-2*x*a)
  cup=(1/H+k*sg)*a+k*(a0-sg-2*x*a)
  varc=base+a**3*(1/H+k*sg)**2/3+D*np.maximum(pos(cup-mh)**2,pos(mh-cm)**2)
  val=x*(M+k*a*(O-sg+(sg-x)*a))-T*varc/(4*(E-k*T*D))
  best=np.maximum(best,val)
 return best
