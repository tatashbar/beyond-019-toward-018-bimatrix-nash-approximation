"""Second rational verifier for adaptive V, adapted from the supplied independent.py.

Usage: python3 -B independent_adaptive.py bands.txt r gamma Vlo Vhi sigma0 trigger guard
Input lines contain upper f g k p rho mu omega Q K0 fee Vactual as decimals
or ratios. Only the final line has upper=0, denoting L.
Requires Python 3.10+ and price_alt.py. Only the price proposal uses
floats. Every test that can cause acceptance uses rational arithmetic.
"""
from fractions import Fraction as R
from functools import cache
from itertools import pairwise, product
from math import ceil
from pathlib import Path
from sys import argv
from price_alt import check_price


def need(test, reason):
    if not test:
        raise ArithmeticError(reason)


b = R(1, 4)
margin = R(1, 10**6)


def pos(x):
    return max(R(0), x)


def square(x):
    return pos(x)**2


def mean(x, y):
    """Average positive part of the linear interpolation from x to y."""
    lo, hi = sorted((x, y))
    if lo >= 0:
        return (lo+hi)/2
    if hi <= 0:
        return R(0)
    return hi**2/(2*(hi-lo))


def num(e):
    """Numerator of theta. The negative square starts at the join."""
    return (v+r*q)**2/4-square(e-(v-r*q)/2)


def denom(e):
    return sigma0*r*(q+e)


@cache
def enclose(t):
    """Upper bound for L max_e e((1+t)theta(e)-t).

    On either side of the join the numerator is cubic and the denominator
    is positive affine. Their four Bernstein coefficients on [x,y] give
    an upper bound by the largest coefficient ratio. Indeed the function
    itself is a convex combination of these ratios at every point.
    """
    join = (v-r*q)/2
    knots = sorted({R(0), pos(join), v})
    target = R(1, 10**11)

    def point(e):
        a = (1+t)*num(e)-t*denom(e)
        da = -2*(1+t)*pos(e-join)-t*sigma0*r
        return L*e*a, L*(a+e*da), denom(e)

    best = R(0)
    work = list(pairwise(knots))
    while work:
        x, y = work.pop()
        u, du, a = point(x)
        w, dw, c = point(y)
        best = max(best, u/a, w/c)
        upper = max((3*u+du*(y-x))/(2*a+c), (3*w-dw*(y-x))/(a+2*c))
        if upper > best+target:
            h = (x+y)/2
            work.extend(((x, h), (h, y)))
    # All pruned intervals have upper bound <= final best + target.
    return best, R(ceil((best+target)*10**10), 10**10)


def charge(t):
    return enclose(t)[1]


def tail_cost(raw):
    values = [charge(pos(-raw)/(1+j*S/12)**2) for j in range(1,25)]
    need(all(0 <= c <= E for c in values), 'tail charge range')
    return (m-2*b)*pos(raw) + S*sum(values)/24


def sign_value(left, right, u, rate):
    """Pointwise upper bound for the sign-set supremum at a box corner."""
    V = u*u*b**3/rate
    result = u*b*mean(left, right)+V/48
    A = u*b*abs(left-right)/2
    B = V/4
    if left*right < 0 and A > B:
        t = left/(left-right)
        h = t*(1-t)
        lower_loss = B*h*h-(2*B*h*(1-2*t))**2/(4*A-2*B)
        result -= pos(lower_loss)
    return result


def boxes(low, high, heads, cap, price, slope, rho, mu, penalty, K0, fee):
    f, g = heads[0][0], heads[1][0]
    zeta = 1-cap-eta
    shift = E/zeta

    def fast(params, start, x, rate):
        F, A, U, T = params
        end = start-x/2
        left = start-(U*A+T)/(cap*F)
        right = end-(U*(A-F/2)+T)/(cap*F)
        constant = b*x*(mean(A, A-F/2)-F*(d+r*x))
        direct = eta*(square(start)-square(end))
        raised = zeta*(square(start-shift)-square(end-shift)+shift*x)
        last = cap*(square(left)-square(right))
        return constant+F*((direct+raised+last)/4+sign_value(left, right, U, rate))

    @cache
    def corner(a, c, y):
        x = (a+c)/2
        ans = y*(penalty-S*(d+r*y)) + (price+slope*y)*(y-x)
        ans += (rho-mu*(c-y))*(c-a)
        ans += square(S*y-x/2)/(4*(1+q*x))
        ans += fast(heads[0], (f*a+g*c+4*S*y)/(4*f), a, r)
        ans += fast(heads[1], (c-a)/4+S*y/g, c, r+4*mu/g)
        ans += L*fee*pos((f*a+g*c)/4+S*y-K0)
        return ans

    curvature = (r*f/2+(f+g)/32, r*g/2+(g*g/f+g)/32+2*mu,
                 2*r*S+S*S*(1/f+1/g)/2)

    def cover(rect, depth):
        largest = max(corner(*point) for point in product(*rect))
        gaps = [w*(j-i)**2/8 for w, (i, j) in zip(curvature, rect)]
        upper = largest+sum(gaps)
        if upper <= -margin:
            return 1, depth, upper
        need(largest <= -margin and depth < 65,
             ('unproved box', rect, ceil(10**9*largest)))
        axis = gaps.index(max(gaps))
        i, j = rect[axis]
        mid = (i+j)/2
        children = [cover(rect[:axis]+(piece,)+rect[axis+1:], depth+1)
                    for piece in ((i, mid), (mid, j))]
        counts, depths, bounds = zip(*children)
        return sum(counts), max(depths), max(bounds)

    result = cover(((q, L), (q, L), (low, high)), 0)
    corner.cache_clear()
    return result


def setup(r_, gamma_, v_, sigma0_, guard):
    global r, gamma, v, sigma0, m, q, S, d, L, eta, E
    r, gamma, v, sigma0 = map(R, (r_, gamma_, v_, sigma0_))
    need(0 < r < 2*b and b <= gamma < 2*b and sigma0 > 0, 'domain')
    m, q = 1-gamma, r/(1-r)
    S, d, L = b/gamma-2*b, r*(1+gamma), 1/q
    need(1 < L < 5 and 0 < S <= 2*b and 0 < v < q, 'range')
    need(sigma0*r*r >= (r*q+v)**2, 'negative correction')
    eta = num(0)/denom(0)
    need(0 < eta < 1 and num(v) == 0, 'theta range')
    enclose.cache_clear()
    E = charge(R(0))
    need(b/gamma**2 <= 4 and 2*b/gamma**3 <= 32 and 4*E < 1, 'weights')
    B, h = 2**62, R(1, 10**40)
    D0 = R(15,B)+R(10,10**19)
    err = (500*D0+R(5000,B)+8000*h
           +2000*(R(2,B)+4*(D0+10*h)/(S*guard)))
    need(m % h == 0 and m/h >= 10**38 and b % h == 0 and err < margin, 'grid')
    return err


def main():
    rr, gg, small, large, ss, trigger, guard = map(R, argv[2:])
    need(0 < small < large and guard > 0, 'history parameters')
    err = setup(rr, gg, small, ss, guard)
    left, right = trigger-guard, trigger+guard
    need(q < left < right < L, 'transition interval')
    lines = [line.strip() for line in Path(argv[1]).read_text().splitlines()
             if line.strip() and not line.lstrip().startswith('#')]
    print('r', r, 'gamma', gamma, 'history', small, large, 'sigma0', sigma0,
          'transition', left, right, 'error', err, 'margin', margin)
    print('band  price_leaves  boxes  depth  ceil(upper * 10^9)')
    low = q
    intervals = cells = deepest = 0
    worst = R(-1000)
    crossed = False
    for index, line in enumerate(lines, 1):
        t, f, g, k, p, rho, mu, slope, Q, K0, fee, actual = map(R, line.split())
        need((t == 0) == (index == len(lines)), 'terminal band')
        high = t or L
        raw = (2-f-g)/4
        offset = p+(m-2*b)*pos(raw)
        if actual != v:
            need(not crossed and actual == large and index > 1, 'history switch')
            need(low == right and prev_low <= left and high >= right,
                 'both bands cover transition')
            need(offset == prev_offset and slope == prev_slope,
                 'agreement on the guard')
            at_guard = prev_offset + prev_slope*right
            low = left
            crossed = True
            setup(rr, gg, large, ss, guard)
        need(low < high <= L and 0 < f <= 3 and 0 < g <= 3, 'range')
        need(q < k < 1-eta and k <= r*(q+v)/(r*q+v), 'cap')
        need(0 < Q <= q+v*min(1,Q/(k*sigma0)) and Q*eta*L <= k, 'high slope')
        need(0 <= slope <= r*S and mu >= 0, 'parameters')
        if index > 1:
            need(offset+low*slope <= prev_offset+low*prev_slope
                 and pos(-raw) >= pos(-prev_raw), 'jumps')
        if raw < 0:
            need(crossed and low > right, 'negative tail position')
            diff = offset + slope*low - at_guard
            gap = low-right
            # A lower bound is needed on the subtracted charge.
            need(gap*(r*gap-diff/S)/low >= E-enclose(-raw)[0],
                 'mixing cost at the lower endpoint')
            penalty = tail_cost(raw)
        else:
            penalty = (m-2*b)*raw+S*E
        A = (3*g-f)/4
        need(0 <= A <= g, 'second head')
        heads = ((f, f, Q, R(0)), (g, A, Q, R(0)))
        n = check_price(r,gamma,S,high,f,g,k,Q,pos(raw),K0,fee)
        count, depth, ub = boxes(low, high, heads, k, p, slope, rho, mu, penalty, K0, fee)
        print(index, n, count, depth, ceil(ub*10**9), flush=True)
        intervals += n
        cells += count
        deepest, worst = max(deepest, depth), max(worst, ub)
        prev_offset, prev_slope, prev_raw, prev_low = offset, slope, raw, low
        low = high
    need(crossed and low == L and worst <= -margin, 'global coverage')
    print('PASS', intervals, 'price leaves,', cells, 'boxes, max depth', deepest)
    print('largest upper bound times 10^9 rounded up', ceil(worst*10**9))


if __name__ == '__main__':
    main()
