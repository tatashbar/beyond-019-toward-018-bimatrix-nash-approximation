"""Direct piecewise integration of the new first-interval identity.
This is a regression test. The uniform bound is proved in the manuscript.
"""
from fractions import Fraction as F
import certify as c

cases=0
H=c.SPL
k=F('1.5')/H
for band in c.DATA:
    if band[11]!=c.vhi: continue
    b,sig=band[12],band[8]/band[3]
    nu=1/H+k*sig
    for a in map(F,('.04','.065','.09','.12','.15','.175')):
        if a>=b or 2*a>=H: continue
        ceiling=sig+(1-2*max(0,nu-k*c.q)*a)/k
        cuts=sorted({F(0),a,b/5,b/2,b*4/5,min(b,H/2),b})
        for vals in ((c.q,F(1),c.L,c.q),(sig,sig,sig,sig),(c.L,F('.7'),c.q,F('.8'))):
            runs=[(u,v,vals[sum(u>=z for z in (b/5,b/2,b*4/5))])
                  for u,v in zip(cuts,cuts[1:])]
            x=sum((v-u)*q for u,v,q in runs)/b
            Vc=sum((v-u)*(q-x)**2 for u,v,q in runs)
            for start in (F('.45'),F('1.8')):
                O=min(start,ceiling)-F('1e-12')
                lhs=linear=mass=W=norm=mean=F(0)
                for l,r,q in runs:
                    h=r-l
                    t=(l+r)/2
                    ramp=lambda z:min(1,2*z/H)
                    mass+=h*ramp(t)
                    if r<=a:
                        G=2*nu*t+k*(O-sig-2*W-q*h)
                        price=lambda z:2*nu*z+k*(O-sig-2*a*x)
                    else:
                        G=ramp(t)
                        price=ramp
                    assert G<=1
                    lhs+=h*q*G
                    linear+=h*(q-x)*price(t)
                    mean+=h*price(t)
                    pl,pr=price(l),price(r)
                    norm+=h*(pl**2+pl*pr+pr**2)/3
                    W+=h*q
                    if r==a: U=W-a*x
                D=a*(1-a/b)
                assert U**2<=D*Vc
                center=x*(mass+k*a*(O-sig+(sig-x)*a))
                assert lhs==center+linear-k*U**2
                var=norm-mean**2/b
                assert linear**2<=var*Vc
                E=c.EPS-c.TOP*k*D
                assert c.TOP*(center-c.TOP*var/(4*E)-lhs)<=c.EPS*Vc
                cases+=1
print('Exact moving-switch identity and variance checks',cases)

