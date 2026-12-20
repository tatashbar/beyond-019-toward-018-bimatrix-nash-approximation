"""Independent exact checks for Zenodo 24614867, supplement sections 3, 5, 6, 7."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
s = Q(124, 625)
lo, hi = Q(4055, 16384), Q(264787, 65536)
assert lo <= s/(1-s) <= (1-s)/s <= hi
A, B = Q(20000001, 10**10), Q(1, 625)
assert B == Q(1, 5)-s and A == 5*B/4+Q(1, 10**10)
assert Q(1,5)-B >= Q(19,100)
assert Q(3, 4)*(Q(1, 2)+5)*(Q(1, 8)+Q(1, 16)) < 1
config = Path(__file__).with_name("constants.txt").read_text().split()
assert len(config) == 40
f = [Q(int(x), 10**9) for x in config[:12]]
p = [Q(int(x), 10**9) for x in config[12:]]
knots = [7,8,9,10,11,12,13,14,16,20,24,32]
assert f[0] == 1 and f[-1] == f[-2] and min(f) == 1 and max(f) <= Q(9,5)
assert all(abs(f[i+1]-f[i])*8 <= 2*(knots[i+1]-knots[i]) for i in range(11))
# h_z(y)=theta(y)(y-z). Its second derivative is affine in z,y.
a, b, c = Q(1,4)+2*p[25], -Q(1,40)+2*p[26], 2*p[27]
assert abs(a)+hi*abs(b)+hi**2*abs(c) <= 1
assert abs(b)+2*hi*abs(c) <= 1
curv = max(2*b+c*(6*y-2*z) for y in (lo,hi) for z in (lo,hi))
assert curv < 0
# Bound size and both absolute partials of the hinge correction at once.
# Every hinge is (z-k)+ for k <= hi, and its slope lies in [0,1].
terms = [(1,0,0), (hi,1,0), (hi,0,1), (hi**2,hi,hi), (hi**2,0,2*hi),
         (hi-lo,1,1), (hi-lo,1,1)]
for i in [4,6,7,8,9,10,11,12,13,14,16,20,24]:
    terms.append((hi-Q(i,8), 1, 0))
for i in [8,10,12,14,16]:
    terms.append((hi*(hi-Q(i,8)),hi,hi-Q(i,8)))
assert len(terms)==25
assert all(sum(abs(p[i])*v for i,v in enumerate(row)) < 18 for row in zip(*terms))
K = 3*2**80
mu = Q(1,2**60) + Q(1,64**20) + Q(20,K) + Q(1,2**40)
C = 3000 + 170 + 320 + 395*38 + 30 + 20
assert C==18550 and Q(1,10**6)-C*mu > Q(983128,10**12)
print("theta curvature max", curv, "upper bound for 18550 mu", C*mu)

# Normalize y=1 and x=1-d, and use t=e/y as the unconstrained scalar.
# Start from (4.6), independently maximize the quadratic by its discriminant.
P, d, t, u, v = sp.symbols("P d t u v")
chi = sp.Rational(19,100)
sh = 64*P**3 / (27*(1+2*P)**3)
quad = (sp.Rational(3,4)*((2*(1-d)/3+4*t/(3*(1+2*P)))*(sp.Rational(1,2)-t)
                            -(1-d)/3)
        -chi*(t-P)**2/(P*(1-2*P))
        +9*sh*(sp.Rational(1,2)-t)**2/(64*chi))
aa,bb,cc = sp.Poly(quad,t).all_coeffs()
neg = chi+P*(1-2*P)*(1/(1+2*P) - P**3/(3*chi*(1+2*P)**3))
assert sp.cancel(aa*P*(1-2*P)+neg)==0
# neg >= chi: P/(1+2P)<=1/4 and 1/(1+2P)>=1/2.
assert 1/(192*chi) < sp.Rational(1,2)
den = 1368000*(1+2*P)**3*neg
target = d**2*(sp.Rational(1,30)+d/80)
residual = sp.Poly(sp.cancel(den*(target-cc+bb**2/(4*aa))),P,d)
# Uniform 4 x 4 tensor tiles, independent of the source's bisection tree.
def prove(g):
    g = sp.Poly(sp.cancel(g),u,v)
    m,n = g.degree_list()
    minima=[]
    for i in range(4):
        for j in range(4):
            h = sp.Poly(g.as_expr().subs({u:(i+u)/4,v:(j+v)/4}),u,v)
            for k in range(m+1):
                for l in range(n+1):
                    coeff = sum(a*sp.Rational(comb(k,r)*comb(l,s),
                                              comb(m,r)*comb(n,s))
                                for (r,s),a in h.terms() if r<=k and s<=l)
                    minima.append(coeff)
    assert min(minima)>0
    print("16 tiles", len(minima), "Bernstein coefficients, minimum", min(minima))

for pp,dd in [(u*v/2,v),(v/2,u*v)]:
    prove(residual.as_expr().subs({P:pp,d:dd})/v**2)
print("PASS tail bound and scalar parameters")
