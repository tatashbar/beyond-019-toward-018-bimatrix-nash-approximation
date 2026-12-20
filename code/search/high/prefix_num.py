import numpy as np
def prefixbound(a,b,t,width,B,Q,rate):
    if width<=0: return 0
    z=width/B
    V=Q*width**2/rate
    d=b-a
    m=a+t*d
    def part(L,R,hi):
        C=R-L
        if C==0:return 0
        u=min(R,max(L,1/(2*z)))
        k=u*(1-z*u)
        U=V*k-.5*np.abs(d)
        def quad(A,H):
            w=np.where(H<0,np.clip(A/np.maximum(-2*H,1e-30),0,C),C)
            return np.maximum(0,w*(A+w*H))
        ans=quad(hi,U)
        return ans
    return Q*width*(t*(a+m)/2+part(0,t,-np.minimum(a,m))+part(t,1,np.maximum(m,b)))

