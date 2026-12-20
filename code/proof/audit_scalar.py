"""Independent scalar certificate for the three-regime, variable-split bound.

Usage:
  python3 -B audit_scalar.py bands.txt r gamma Vlo Vmid Vhi sigma0 xi1 xi2 guard H D Y0 Y1 E1

All inputs are exact fractions or decimals. This program checks complete
scalar box coverage including both trigger overlaps. It does not check
the price subproblems, adaptive and security lemmas or their error ledger.
The scalar margin is 10^-6. Requires only the Python standard library.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product, groupby
from math import ceil
from pathlib import Path
from sys import argv


def require(test, message):
    if not test:
        raise ArithmeticError(message)


if len(argv) != 16:
    raise SystemExit(__doc__)
(r, gamma, small, medium, large, sigma0, xi1, xi2, guard,
 H, D, Y0, Y1, E1) = map(F, argv[2:])
half = F(1, 2)
require(0 < r < half and 0 < gamma < half and sigma0 > 0, 'invalid model')
q, S, m = r/(1-r), 1/(4*gamma)-half, 1-gamma
L = 1/q
require(0 < small < medium < large < q, 'unordered gains')
require(q < xi1-guard < xi1+guard < xi2-guard < xi2+guard < L, 'triggers')
require(0 < E1 <= D <= H <= 1 and q < Y0 < Y1 < xi2+guard, 'rebate parameters')
weight = D/H
margin = F(1, 10**6)


def p(v):
    return max(F(0), v)


def sq(v):
    return p(v)**2


@cache
def charge(V, t):
    # On [0,V] the objective is concave. The tangent at any trial point
    # is a global upper bound. Use BOTH original endpoints to bound it.
    # Bisection here only finds a useful point.
    require(t >= 0, 'negative charge argument')
    lo, hi = F(0), V
    join = (V-r*q)/2
    scale = (1+t)/(sigma0*r)
    for _ in range(40):
        z = (lo+hi)/2
        n = (V+r*q)**2/4-sq(z-join)
        value = L*(scale*z*n/(q+z)-t*z)
        deriv = L*(scale*(q*n-2*p(z-join)*z*(q+z))/(q+z)**2-t)
        if deriv > 0:
            lo = z
        else:
            hi = z
    upper = max(value-deriv*z, value+deriv*(V-z))
    require(upper >= 0, 'charge below feasible zero')
    return F(ceil(upper*10**12), 10**12)


def sign_bound(left, right, Q, width, rate):
    # This is evaluated only at corners. Reflect the chord to make it
    # decreasing. D/12 is the full Green norm multiplied by Q^2/rate.
    u, v = max(left, right), min(left, right)
    scale = Q*width
    Dg = Q**2*width**3/(4*rate)
    free = Dg/12
    if v >= 0:
        return free + scale*(u+v)/2
    if u <= 0:
        return free
    B = scale*(u-v)/2
    if B <= Dg:
        return free + scale*u*u/(2*(u-v))
    # The monotone first variation gives an optimal prefix. If its
    # relative length is s the objective less 'free' is
    # scale*(s*u+(v-u)*s^2/2) - Dg*s^2*(1-s)^2.
    # Its second derivative is <= -2*B+Dg < 0. Bound by a quadratic
    # with this curvature at a trial point, then maximize on the line.
    a, b = F(0), F(1)
    for _ in range(9):
        s = (a+b)/2
        derivative = scale*((1-s)*u+s*v)-2*Dg*s*(1-s)*(1-2*s)
        if derivative >= 0:
            a = s
        else:
            b = s
    value = scale*(s*u+(v-u)*s*s/2)-Dg*s*s*(1-s)**2
    return free + value + derivative**2/(4*B-2*Dg)


def security(lo, hi, V):
    # Use the branch covering the band interior, extended to its closure.
    # At a shared endpoint both neighboring bands are certified.
    for j in range(4):
        cutoff = F(29+4*j, 100)
        require(not lo < cutoff < hi, 'band straddles a security step')
        if hi <= cutoff:
            return F(1, 50*2**j), F(0)
    return F(0), (F(114, 10**6) if V == small else F(0))


def verify_band(domain,split,lo, hi, f, g, k, pi, rho, nu, omega, Q, K0, C, V, t1):
    t2 = half-t1
    require(q <= lo < hi <= L and min(f, g, t1, t2, k, Q, V, K0) > 0,
            'invalid band domain')
    require(min(nu, omega, C) >= 0 and C < r, 'invalid covariance or price')
    chi, step = security(lo, hi, V)
    eta = ((V+r*q)**2/4-sq((r*q-V)/2))/(sigma0*r*q)
    zeta = 1-k-eta
    require(eta > 0 and zeta > 0, 'bad hinge coefficient')
    E = charge(V, F(0))
    gap = E/zeta
    # Tail charge upper sum on 24 intervals of equal w-mass.
    raw = half-f*t1-g*t2
    fee = (m-half)*p(raw)
    fee += S*sum(charge(V, p(-raw)/(1+S*F(i, 12))**2)
                 for i in range(1, 25))/24
    cap = F(0) if hi <= Y0 else (E1 if hi <= Y1 else D)
    # F, length, initial A, effective variance rate
    heads = ((f, t1, f, r-C),
             (g, t2, g-t1*(g+f), r+nu/(t2*g)))

    @cache
    def corner(x1, x2, y):
        U = t1*x1+t2*x2
        K = f*t1*x1+g*t2*x2+S*y
        total = x1*C*p(K+chi-K0)
        total += step+chi*((1-r)*(y-q)+F(14,10**7)-U-F(1,5)*y)
        total += (pi+omega*y)*(y-2*U)+(rho+nu*(y-x2))*(x2-x1)
        total += y*fee-r*((1+gamma)*K+S*y*y+f*t1*x1*x1+g*t2*x2*x2)
        lag = S*y-U
        total += ((1-weight)*sq(lag)+weight*sq(lag+cap/weight))/(4+8*q*U)
        starts = ((K+chi)/f, (S*y+chi)/g+t2*x2-t1*x1)
        for j,((Fj,width,A,rate),mu,start) in enumerate(zip(heads,(x1,x2),starts)):
            end = start-2*width*mu
            Afinal = A-2*width*Fj
            total += mu*(sq(A)-sq(Afinal))/(4*Fj)
            total += Fj*width*mu*E
            a = start-Q*A/(Fj*k)
            b = end-Q*Afinal/(Fj*k)
            total += Fj*(eta*(sq(start)-sq(end))
                         + zeta*(sq(start-gap)-sq(end-gap))
                         + k*(sq(a)-sq(b)))/4
            if j or split is None:
                total+=Fj*sign_bound(a,b,Q,width,rate)
            else:
                pieces=((1,F(0),split),(0,split,F(1))) if split>=0 else (
                    (0,F(0),1+split),(1,1+split,F(1)))
                for i,i0,i1 in pieces:
                    h=i1-i0
                    if h==0:continue
                    err=Q*width**2/rate*(h*(2-h))**2/8
                    l=a+i0*(b-a)+(1-2*i)*err
                    u=a+i1*(b-a)+(1-2*i)*err
                    av=p(l) if l==u else (sq(u)-sq(l))/(2*(u-l))
                    total+=Fj*Q*h*width*(av+i*err)
        return total

    # Sum the separate curvature costs of the negative mean squares,
    # the covariance term, and the final endpoints. Inflate by 5%, 7%
    # and 9% to give a different split schedule from the main checks.
    curvature = [2*r*f*t1, 2*r*g*t2+2*nu, 2*r*S]
    endpoints = ((f, (-t1, t2*g/f, S/f)), (g, (-t1, -t2, S/g)))
    for Fj, gradient in endpoints:
        for i, slope in enumerate(gradient):
            curvature[i] += Fj*slope*slope/2
    bounds = [v*F(105+2*i, 100) for i, v in enumerate(curvature)]
    pending = [(((q, L), domain, (lo, hi)), 0)]
    count = deepest = 0
    peak = None
    while pending:
        box, depth = pending.pop()
        gaps = [c*(b-a)**2/8 for c, (a, b) in zip(bounds, box)]
        upper = max(corner(*pt) for pt in product(*box)) + sum(gaps)
        if upper <= -margin:
            peak = upper if peak is None else max(peak, upper)
            count += 1
            deepest = max(deepest, depth)
            continue
        require(depth < 75 and upper-sum(gaps) <= -margin,
                ('unresolved scalar box', box, upper))
        i = gaps.index(max(gaps))
        l, u = box[i]
        mid = (l+u)/2
        for piece in ((l, mid), (mid, u)):
            pending.append((box[:i]+(piece,)+box[i+1:], depth+1))
    corner.cache_clear()
    return count, deepest, peak


rows = [tuple(map(F, s.split())) for s in Path(argv[1]).read_text().splitlines()
        if s.strip() and not s.lstrip().startswith('#')]
require(rows and all(len(row) == 13 for row in rows), 'expected 13 rational fields')
require(all((row[0] == 0) == (i == len(rows)-1) for i, row in enumerate(rows)),
        'only the final endpoint should be zero')
groups = [(v, list(part)) for v, part in groupby(rows, key=lambda row: row[11])]
require([g[0] for g in groups] == [small, medium, large], 'unexpected label sequence')
ranges = [(q, xi1+guard), (xi1-guard, xi2+guard), (xi2-guard, L)]
peaks = []
index = total = depth = 0
print('parameters', *argv[2:])
print('band boxes depth ceil(upper*10^9)')
for (_, part), (lo, last) in zip(groups, ranges):
    for row in part:
        hi = row[0] or L
        index += 1
        runs=[((q,L),None)]
        if 47<=index<=72:
            u,v,w=map(F,('.77','.92','1.12'))
            runs=[((q,u),F(0)),((u,v),F('-.18' if index<=51 else '-.13')),
                  ((v,w),None),((w,L),F('.71' if index<=59 else '.66'))]
        counts,depths,bounds=zip(*(verify_band(dom,sp,lo,hi,*row[1:]) for dom,sp in runs))
        boxes, height, ub=sum(counts),max(depths),max(bounds)
        peaks.append(ub)
        total += boxes
        depth = max(depth, height)
        print(index, boxes, height, ceil(ub*10**9), flush=True)
        lo = hi
    require(lo == last, 'uncovered regime endpoint')
print('PASS scalar only', r, 'bands', index, 'boxes', total,
      'depth', depth, 'ceil(upper*10^9)', ceil(max(peaks)*10**9))
