import numpy as np
def W(a,b,z):
 l=np.minimum(a,b);r=np.maximum(a,b)
 return l*l*((3*r-l)/6-z*r*r/4)
def K(a,b,z):
 l=np.minimum(a,b)
 return a*b-a*a*.5+np.maximum(0,a-b)**2*.5-z*a*b*b*.5
def secondary(C,D,t,w,b0,Q,R,x2,s,w0,ap,bp):
 z=w/b0
 H=np.clip(ap-w0*(x2-1),0,1)
 F=np.clip(bp-s*(x2-1),0,1)
 rr=R-Q*w*z*(w0*t*t+s*(1-t*t))
 if rr<.001:raise ValueError
 U=Q*w*w/rr
 G=H-F
 def norm(H,F):return F*F*W(1,1,z)+G*G*W(t,t,z)+2*F*(H-F)*W(t,1,z)
 score=norm(H,F)*U
 for l,h in ((0,t),(t,1)):
   if l==0: q2=U*(H-.5);q1=U*(1-z/2 - F*(2-z) - G*(2*t-z*t*t));q0=C
   else:q2=U*(F-.5);q1=U*(1-z/2-F*(2-z)+z*G*t*t);q0=C-U*G*t*t
   q1+=D-C
   st=np.minimum(q2,0.)*(h-l)**2/4
   i0=q0+l*(q1+l*q2)-st
   i1=q0+h*(q1+h*q2)-st
   score+=(h-l)/2*np.where(np.minimum(i0,i1)>=0,i0+i1,np.maximum(np.maximum(i0,i1),0)**2/np.maximum(abs(i0-i1),1e-20))
 d=np.abs(D-C)
 h=np.where(C>=D,H,1-H)
 f=np.where(C>=D,F,1-F)
 u=np.clip(np.where(C>=D,C,-C)/np.maximum(d,1e-30),0,1)
 psi=W(u,u,z)-2*f*W(u,1,z)-2*(h-f)*W(u,t,z)+norm(h,f)
 psi1=2*(K(u,u,z)-f*K(u,1,z)-(h-f)*K(u,t,z))
 P=np.where(np.minimum(C,D)>=0,C+D,np.maximum(np.maximum(C,D),0)**2/np.maximum(abs(C-D),1e-20))/2
 loss=U*(psi+U*psi1*psi1/np.maximum(2*d-4*U*min(1-z/2,1/(4*z)),1e-16))
 return Q*w*np.minimum(score,np.where(d>2*U*(1-z/2),P+loss,1e4))
