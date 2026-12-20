"""Check the algebraic intersections in Kadlec, Hexagon 2612.01015v1.
Requires SymPy 1.14.0. Does not assume or test a general game algorithm.
"""
import sympy as sp
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
s,r,t = sp.symbols('s r t')
Q=sp.Rational
m=s/(1-s)
w=1-m
def clear(e):
    return sp.together(e).as_numer_denom()[0]
first = clear(r**2+w*m*(1-r)**2-s*(1+r**2+m))
second = clear(w*r**2+(1-r)**2/m-s*(1+r**2+1/m))
tangent = clear(s*(1+t)**3-(1+w))
anchor = r**2-t**3+1
def check(poly,degree,prime,left,right,prefix):
    factors=sp.factor_list(poly,s)[1]
    p,=[sp.Poly(f,s) for f,e in factors if sp.degree(f,s)==degree]
    assert sp.Poly(p,s,modulus=prime).is_irreducible
    assert p.count_roots(left,right)==1
    a,b=Q(prefix,10**12),Q(prefix+1,10**12)
    assert left<a<b<right and p.eval(a)*p.eval(b)<0
    print('degree',degree,'bracket',a,b,'P',p.all_coeffs())
check(sp.resultant(first,second,r),10,3,Q(1,5),Q(21,100),208144800913)
check(sp.resultant(sp.resultant(first,anchor,r),tangent,t),30,7,Q(19,100),Q(1,5),196275178518)
# Independent check of Kadlec's one-parameter primal family.
u,p,beta=sp.symbols('u p beta',positive=True)
k=(p/(1-p))**2
a=(1-p)/beta
b=(1-p**2)/beta
L=beta*k*u/(1+beta*(k-1)*u)
R=p**2/(1-beta*u)
def E(G): return sp.diff((1-beta*u)*G,u)
def B(G): return sp.diff(u*(1-G),u)
for expr in [L.subs(u,0),L.subs(u,a)-p,R.subs(u,a)-p,R.subs(u,b)-1,
        E(L)-beta*k*B(L),E(R),B(R)-(1-p**2/(1-beta*u)**2),
        B(L)*(1+beta*(k-1)*u)**2*(1-p)**2
        -(1-p-beta*u)*(1-p+(2*p-1)*beta*u),
        (1-beta*a)*p-p**2,beta*a*(1-p)-(1-p)**2]:
    assert sp.cancel(expr)==0
print("PASS two intersections and primal identities")
# Exclude spurious resultant intersections. All bisections keep rational bounds.
def bisect(F,lo,hi):
    assert F(lo)<0<F(hi)
    for _ in range(80):
        mid=(lo+hi)/2
        if F(mid)<0: lo=mid
        else: hi=mid
    return lo,hi
def gap(z,R):
    m=z/(1-z)
    return (1-z)*R**2 + (m-m**2)*(1-R)**2-m
for offset in (0,1):
    z=Q(208144800913+offset,10**12)
    l,h=bisect(lambda u:gap(z,u),Q(526,1000),Q(527,1000))
    # H2 decreases in r near this root.
    for Rval in [l,h]:
        H2=second.subs({r:Rval,s:z})
        assert H2*(-1)**offset>0
for offset in (0,1):
    z=Q(196275178518+offset,10**12)
    tl,th=bisect(lambda tval:z*(1+tval)**3-(2-z/(1-z)),Q(1075,1000),Q(1077,1000))
    for u in [tl,th]:
        l,h=bisect(lambda rval:rval*rval-(u**3-1),Q(495,1000),Q(496,1000))
        assert gap(z,l)*(-1)**offset>0 and gap(z,h)*(-1)**offset>0
print("PASS real branch signs")
