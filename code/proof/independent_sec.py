"""Second rational verifier for adaptive V, adapted from the supplied independent.py.

Usage: python3 -B independent_sec.py bands.txt r gamma Vlo Vmid Vhi sigma0 xi1 xi2 guard H D Y0 Y1 e1
Input lines contain upper f g k p rho mu omega Q K0 fee Vactual b1 as decimals
or ratios. Only the final line has upper=0, denoting L.
Requires Python 3.10+ and price_sec.py. Only the price proposal uses
floats. Every test that can cause acceptance uses rational arithmetic.
"""
from fractions import Fraction as R
from functools import cache
from itertools import pairwise, product
from math import ceil
from pathlib import Path
from sys import argv
from price_sec import check_price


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


def sign_value(left, right, u, rate, b):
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


def boxes(low, high, heads, cap, price, slope, rho, mu, penalty, K0, fee, H, lag, D, chi, extra, projected,index):
    f, g = heads[0][0], heads[1][0]
    b1, b2 = heads[0][3], heads[1][3]
    zeta = 1-cap-eta
    shift = E/zeta

    def fast(params, start, x, rate):
        F, A, U, b = params
        end = start-2*b*x
        left = start-(U*A)/(cap*F)
        right = end-(U*(A-2*b*F))/(cap*F)
        constant = b*x*(mean(A, A-2*b*F)-F*(d+r*x))
        direct = eta*(square(start)-square(end))
        raised = zeta*(square(start-shift)-square(end-shift)+4*b*shift*x)
        last = cap*(square(left)-square(right))
        if params is heads[0] and forecast is not None:
            split=forecast
            if split < 0:
                left,right=right,left
                split=-split
            at_cut=(1-split)*left+split*right
            scale=U*b**2/(8*rate)
            bound=scale*(1-(1-split)**2)**2
            cost=split*(bound+mean(left-bound,at_cut-bound))
            bound=scale*(1-split**2)**2
            cost+=(1-split)*mean(at_cut+bound,right+bound)
            gain=cost*b*U
        else:
            gain=sign_value(left,right,U,rate,b)
        return constant+F*((direct+raised+last)/4+gain)

    @cache
    def corner(a, c, y):
        x = 2*(b1*a+b2*c)
        ans = y*(penalty-S*(d+r*y)) + (price+slope*y)*(y-x)
        ans += (rho-mu*(c-y))*(c-a)
        z = S*y-x/2
        share = D/H
        ans += ((1-share)*square(z)+share*square(z+H*lag/D))/(4*(1+q*x))
        ans += fast(heads[0], (f*a*b1+g*c*b2+S*y+chi)/f, a, (r-fee if projected else r))
        ans += fast(heads[1], c*b2-a*b1+(S*y+chi)/g, c, r+mu/(g*b2))
        ans += (a if projected else L)*fee*pos((f*a*b1+g*c*b2)+S*y+chi-K0)
        ans += extra+chi*((1-r)*(y-q)+R('.0000014')-x/2-R('.20')*y)
        return ans

    curvature = (2*b1*r*f+(f+g)*b1**2/2, 2*b2*r*g+(g*g/f+g)*b2**2/2+2*mu,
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

    cuts=[q,L]
    choices=[None]
    if index in range(47,73):
        cuts=[q,R(77,100),R(23,25),R(28,25),L]
        choices=[R(0),-R(18 if index<52 else 13,100),None,R(71 if index<60 else 66,100)]
    totals=[]
    for forecast,ends in zip(choices,pairwise(cuts)):
        corner.cache_clear()
        totals.append(cover(((q,L),ends,(low,high)),0))
    n,dmax,bds=zip(*totals)
    result=sum(n),max(dmax),max(bds)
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


def security(low,high):
    """Return step height and a charge for the end of the final step."""
    for t, amount in [('.29','.02'),('.33','.01'),('.37','.005'),('.41','.0025')]:
        edge=R(t)
        need(not low<edge<high, 'unresolved security step')
        if high<=edge:
            return R(amount), R(0)
    extra = R('.000114') if low<R('.44998') and high>R('.41') else R(0)
    return R(0), extra


def main():
    rr, gg, small, medium, large, ss, xi1, xi2, guard, H, D, y0, y1, e1 = map(R, argv[2:])
    need(0 < small < medium < large and guard > 0, 'history parameters')
    err = setup(rr, gg, small, ss, guard)
    left, right = xi1-guard, xi2+guard
    need(q < left < xi1+guard < xi2-guard < right < L, 'transition interval')
    need(q < y0 < y1 < right and 0 < e1 <= D <= H <= 1, 'lag thresholds')
    length=R('.5')-gamma
    slope_drop=1-r-R('.20')
    need(xi1-guard==R('.44998') and R('.41')<=y0 and q<R('.29') and E<=R('.0000014'), 'security parameters')
    need(slope_drop>0 and 1/(2*length)>=2 and
         r*length**2<=R('.03998')*slope_drop*S, 'security step separation')
    need(length*r*R('.0025')<=R('.000114'), 'security charge')
    need(gamma+R('.20')<R('.5') and 4*R(1,10**40)/S<R(1,24), 'tail mesh')
    cuts = (y0,y1)
    levels = (R(0),e1)
    cut_b = {}
    def rebate(z):
        return min(D,*(level+r*square(z-cut)/z for cut,level in zip(cuts,levels)))
    lines = [line.strip() for line in Path(argv[1]).read_text().splitlines()
             if line.strip() and not line.lstrip().startswith('#')]
    print('r', r, 'gamma', gamma, 'history', small, medium, large, 'sigma0', sigma0,
          'transition intervals', left, xi1+guard, xi2-guard, right, 'error', err, 'margin', margin)
    print('band  price_leaves  boxes  depth  ceil(upper * 10^9)')
    low = q
    intervals = cells = deepest = 0
    worst = R(-1000)
    crossed = 0
    for index, line in enumerate(lines, 1):
        t, f, g, k, p, rho, mu, slope, Q, K0, fee, actual, b1 = map(R, line.split())
        need((t == 0) == (index == len(lines)), 'terminal band')
        high = t or L
        b2 = R(1,2)-b1
        need(b1 > 0 and b2 > 0 and (b1*10**40).denominator == 1, 'segment split')
        raw = R(1,2)-f*b1-g*b2
        offset = p+(m-2*b)*pos(raw)
        if actual != v:
            need(crossed<2 and actual == (medium,large)[crossed] and index > 1,
                 'history switch')
            trigger=(xi1,xi2)[crossed]
            left,right=trigger-guard,trigger+guard
            need(low == right and prev_low <= left and high >= right,
                 'both bands cover transition')
            need(offset == prev_offset and slope == prev_slope,
                 'agreement on the guard')
            at_guard = prev_offset + prev_slope*right
            low = left
            crossed += 1
            setup(rr, gg, actual, ss, guard)
        need(low < high <= L and 0 < f <= 3 and 0 < g <= 3, 'range')
        need(q < k < 1-eta and k <= r*(q+v)/(r*q+v), 'cap')
        need(0 < Q <= q+v*min(1,Q/(k*sigma0)) and Q*eta*L <= k, 'high slope')
        need(0 <= slope <= r*S and mu >= 0, 'parameters')
        need(0 <= fee < r, "first block variance budget")
        chi,extra=security(low,high)
        need(length*chi<=gamma*q*(b1*f+b2*g+S), 'security absorption')
        if index > 1:
            need(offset+low*slope <= prev_offset+low*prev_slope
                 and pos(-raw) >= pos(-prev_raw), 'jumps')
        need(high<=y0 or slope==0, 'positive slope beyond first threshold')
        for cut in cuts:
            if low<=cut<=high:
                height=r*cut-(offset+slope*cut)/S
                cut_b[cut]=max(height,cut_b.get(cut,height))
        if raw < 0:
            need(crossed==2 and low > right, 'negative tail position')
            # Prove guard, then both disjoint thresholds.
            worst_loss = E-enclose(-raw)[0]
            def check_pair(threshold,height,leaked):
                gap=r*low-(offset+slope*low)/S-height
                fraction=1-threshold/low
                need(fraction*gap>=leaked+worst_loss,('payment',index,threshold))
            check_pair(right,r*right-at_guard/S,R(0))
            for cut,level in zip(cuts,levels):
                check_pair(cut,cut_b[cut],pos(rebate(high)-level))
            penalty = tail_cost(raw)
        else:
            penalty = (m-2*b)*raw+S*E
        A = (1-b1)*g-b1*f
        need(0 <= A <= g, 'second head')
        heads = ((f, f, Q, b1), (g, A, Q, b2))
        n = check_price(r,gamma,S,high,f,g,k,Q,pos(raw),K0,fee,b1,H*rebate(low)/D,rebate(low),chi)
        lag = D if high>y1 else (e1 if high>y0 else R(0))
        count, depth, ub = boxes(low, high, heads, k, p, slope, rho, mu, penalty, K0, fee, H, lag, D, chi, extra, True,index)
        print(index, n, count, depth, ceil(ub*10**9), flush=True)
        intervals += n
        cells += count
        deepest, worst = max(deepest, depth), max(worst, ub)
        prev_offset, prev_slope, prev_raw, prev_low = offset, slope, raw, low
        low = high
    need(crossed==2 and low == L and worst <= -margin, 'global coverage')
    print('PASS', intervals, 'price leaves,', cells, 'boxes, max depth', deepest)
    print('largest upper bound times 10^9 rounded up', ceil(worst*10**9))


if __name__ == '__main__':
    main()
