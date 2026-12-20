import forecast_sec as fs
"""Independent rational checks of a four-gain, two-head certificate.

python3 -B independent_sec.py bands.txt r gamma Vlo Vmid Vhi sigma0 xi1 xi2 guard H D Y0 Y1 E1
Rows have fields u f g k p rho nu omega Q K0 C V b1 ratio share extra k2 Q2.
The inserted gain is .045 with threshold .62999. Python 3.10+.
Only price proposals may use floating point.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, product
from math import ceil
from pathlib import Path
from sys import argv
from os import getenv
# Optional distribution of whole rows. With no environment both run the entire proof.
rank=int(getenv('CERT_RANK',0))
workers=int(getenv('CERT_WORKERS',1))
if not 0<=rank<workers:raise ValueError('index')

from price_sec import check_price,check_fold
from low_sec import low_head,low_price
from joint_sec import ranges,common2
from dataclasses import replace

HALF = F(1, 2)
ZERO = F(0)
MARGIN = F(1, 10**6)
MESH = F(1, 10**40)
T, RT, XC = map(F, ('1.38', '.059', '.97'))
LOW_COST = F('.0005')
STEPS = 128
# Local parameters of the continuous historical discount.
LAM, CO, EPS, TOP, SPL, ON = (F(getenv(name,default)) for name,default in
                             zip(('LAM','CO','EPS','TOP','SPL','ON'),
                                 ('.158','.76','.009','.0067','.35','.065')))
MIDGAIN = F('.045')
MIDREF = F('.66')
MIDDLE = tuple(map(F,('.201','.73','.009','.00361','.356','.023','.417')))
ET, NEGW = F(getenv('ET','.053')), F(1,10**12)
KC, TRIM, PARTS = F(getenv('KC','.38')), F('.0001'), 128
# The conditional-centering boundaries can be changed when bands move.
FIRST, LAST, RIGHT_EDGE, LEFT_EDGE = (int(getenv(name,default)) for name,default in
        zip(('FIRST','LAST','RIGHT_EDGE','LEFT_EDGE'),(48,73,52,60)))


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def plus(z):
    return max(ZERO, z)


def area(a, b, length):
    """Integral of the positive part of a chord on [0,length]."""
    if a > b:
        a, b = b, a
    if b <= 0:
        return ZERO
    if a < 0:
        length *= b/(b-a)
        a = ZERO
    return length*(a+b)/2


def change(a, b):
    return (plus(a)-plus(b))*(plus(a)+plus(b))


@dataclass(frozen=True)
class Line:
    u: F
    f: F
    g: F
    k: F
    p: F
    rho: F
    nu: F
    omega: F
    Q: F
    K: F
    fee: F
    v: F
    b: F
    ratio: F
    share: F
    extra: F
    k2: F
    Q2: F
    ratio2: F = ZERO
    share2: F = ZERO

    @property
    def c(self):
        return HALF-self.b

    @property
    def A(self):
        return self.g*(1-self.b)-self.f*self.b

    @property
    def raw(self):
        return HALF-self.g*self.c-self.f*self.b


@dataclass(frozen=True)
class History:
    r: F
    v: F
    sigma: F

    @property
    def terms(self):
        if self.v < MIDGAIN:
            return tuple(map(F,('.17','.32','.005','.00165','.38','.015','.55')))
        if self.v == MIDGAIN:
            return MIDDLE
        return LAM, CO, EPS, TOP, SPL, ON, KC

    def __post_init__(self):
        q = self.r/(1-self.r)
        require(0 < self.v < q and self.sigma*self.r**2 >= (self.v+self.r*q)**2,
                'invalid history range or derivative condition')
        require(0 < self.eta < 1 and self.bounds(ZERO)[1] < F(1, 4), 'history maximum')

    def theta(self, e):
        z = self.r**2/(1-self.r)
        return ((self.v+z)**2-plus(2*e+z-self.v)**2)/(4*self.sigma*(z+self.r*e))

    @property
    def eta(self):
        return self.theta(ZERO)

    @cache
    def bounds(self, t, rebate=False):
        """Sandwich the extremum by sampling and cubic Bernstein ratios.

        After multiplying by the positive affine denominator, each piece
        is cubic. The two interior Bernstein coefficients are determined
        by the endpoint derivatives. Pruning uses all four ratios.
        """
        r, v, sigma = self.r, self.v, self.sigma
        q = r/(1-r)
        require(t >= 0, 'negative correction argument')
        center = (v-r*q)/2
        nodes = sorted({ZERO, plus(center), v})
        LAM,CO,_,TOP,_,_,_ = self.terms
        kink = v-TOP/LAM
        if rebate and 0 < kink < v:
            nodes = sorted(set(nodes+[kink]))
        scale = sigma*r
        def jet(x, moving):
            s = plus(x-center)
            den = (q+x)*scale
            core = (1+t)*((v+r*q)**2/4-s*s)-t*den
            slope = -2*(1+t)*s-t*scale
            adj = CO*min(TOP,LAM*(v-x)) if rebate else ZERO
            derivative = -CO*LAM if rebate and moving else ZERO
            return (x*core/q-adj*den,
                    (core+x*slope)/q-derivative*den-adj*scale, den)
        best = ZERO
        atol = F(1, 10**11)
        todo = list(pairwise(nodes))
        while todo:
            a, b = todo.pop()
            y0, d0, w0 = jet(a, a >= kink)
            y1, d1, w1 = jet(b, a >= kink)
            best = max(best, y0/w0, y1/w1)
            middle = max((3*y0+(b-a)*d0)/(2*w0+w1),
                         (3*y1-(b-a)*d1)/(w0+2*w1))
            if middle > best+atol:
                h = (a+b)/2
                todo += [(a, h), (h, b)]
        return best, F(ceil((best+atol)*10**10), 10**10)


@cache
def support_affine(label,z):
    # Differentiate p via p=(V-e) h(e), h=e(rq+e)/(sigma*r*q*(q+e)).
    r, v = label.r,label.v
    q = r/(1-r)
    require(0 < z <= v and z >= (v-r*q)/2, 'support point outside descending numerator')
    scale = 1/(label.sigma*q*r)
    h = z*(1-r/(q+z))*scale
    dh = (1-r*q/(q+z)**2)*scale
    # q(1-r)=r, hence (rq+z)/(q+z) = 1-r/(q+z).
    price = label.bounds(ZERO)[1]
    intercept = price-(v-z)**2*dh
    drop = (h-(v-z)*dh)/LAM
    require(0 < intercept <= price and intercept < F(7,500)
            and intercept <= drop*TOP and NEGW >= 400*MESH,
            'invalid negative saving')
    return intercept,drop

@cache
def suffix_pieces(label):
    # All pairwise intersections on the upper envelope and both endpoints.
    lines=[(ZERO,ZERO)]+[support_affine(label,z) for z in (F(13,250),ET,F(17,250),label.v)]
    def curve(x):return max(a-b*x for a,b in lines)
    pts={(ZERO,curve(ZERO)),(TOP,curve(TOP))}
    for a,b in lines:
        for c,d in lines:
            if b<=d:continue
            x=(a-c)/(b-d)
            if ZERO<x<TOP and curve(x)==a-b*x:
                pts.add((x,a-b*x))
    return tuple(sorted(pts))

def suffix_area(end,span,s):
    # Integral of clamp(1-u/s) over [end, end + span].
    stop=end+span
    floor=max(ZERO,end)
    peak=min(s,stop)
    full=plus(min(stop,ZERO)-end)
    return full+plus(peak-floor)*(1-(peak+floor)/(2*s))


def check_discount(label):
    """Certify all scalar requirements of the iterative-cutoff lemma."""
    r,v = label.r,label.v
    q = r/(1-r)
    LAM, CO, EPS, TOP, SPL, ON, KC = label.terms
    if v>MIDGAIN:
        suffix_pieces(label)
    onset = ON-TRIM
    bv = r*(q+v)/(r*q+v)
    require(0 < TOP < F('.01') and LAM > 0 and CO >= 0 and EPS > 0
            and 0 < SPL <= 1 and KC > r and onset > 0 and TRIM >= 400*MESH,
            'continuous discount parameters')
    require(label.bounds(ZERO,True)[1] + CO*TOP < F(1,4), 'lag transfer')
    require((bv-KC)*onset >= TOP, 'first high slack')
    require((1-KC-label.eta)*onset >= TOP+label.bounds(ZERO)[1], 'second high slack')
    # The flat component is checked by monotonicity. On the descending
    # component Theta(e)/(v-e) >= (q+e/r)/(sigma*(q+e)).
    join = v-TOP/LAM
    require(0<join<v, "nonempty discount ramp")
    require(SPL*(q+join/r) >= label.sigma*LAM, 'transposed saving')
    require(SPL*label.theta(join)*(q+join) >= min(TOP,LAM*v), 'flat saving')
    if v>MIDGAIN:
        floor=F(33,1000)
        require(floor<ON and floor*TRIM/ON>=400*MESH and
                onset*floor*(1-label.eta-KC)/ON>=label.bounds(ZERO)[1]+floor*TOP/ON,
                'negative shift on second prefix')
        require(r<F(35,100) and KC*(F(35,100)-r)<=r*F(35,100) and
                177*r<=35 and q+v<F(35,100),'alpha span')
        rectangles=[(F(35,100),F(1),KC)]
        for lo,hi in pairwise(F(i,100) for i in range(35,102,2)):
            upper=r*(lo**2-F(177,100)*r*r)/(lo-r)**2
            # Write r(1+2u-.77u^2), u=r/(lo-r), over a common denominator.
            for gap in (0,45,90):
                loss=lo*gap/1000
                rectangles.append((hi,F(865,910+gap),max(q,min(upper-loss,KC))))
    for a,b in ((ZERO,join),(join,v)):
        if a==b:
            continue
        for low, high in pairwise(a+(b-a)*i/PARTS for i in range(PARTS+1)):
            if v>MIDGAIN:
                upper_q=q+high
                lower_q=q+low
                base=1-label.theta(low)
                z=upper_q*label.theta(high)
                for factor,mass,price in rectangles:
                    boundary=mass*upper_q/(q+high/r)
                    # The bound at the switch after clearing denominators.
                    d=base*(factor*boundary-price*upper_q)
                    n=price*(factor-base*lower_q)
                    require(q+v<factor and 0<n<=d and base*boundary>=price,'zero price cut')
                    if a<join:
                        require(z*(d-mass*n)>=TOP*d,'zero price plateau')
                    else:
                        require((q+low/r)*(d-mass*n)>=LAM*label.sigma*d,'zero price ramp')
                    require((1-mass)*z+onset*(base*boundary-price)>=min(TOP,LAM*(v-low)),'zero price endpoint')
                continue
            factor = q+high-KC*(q+high/r)/(1-label.theta(low))
            if a<join:
                require(label.theta(high)*factor >= TOP, ('flat cut', low))
            else:
                require((q+low/r)*factor >= LAM*label.sigma*(q+high),
                        ('falling cut', low))


@cache
def first_constants(h,SPL):
    # H(l)=min(1,2l/SPL), use the uniform distribution of H on the ramp.
    ramp = min(SPL/2,h)
    max_h = ramp*2/SPL
    first = (h-ramp) + ramp*max_h/2
    second = (h-ramp) + ramp*max_h**2/3
    variance = second-first**2/h
    return max_h, first, variance


def second_ramp(label,total,start):
    upper=label.terms[5]
    if label.v<=MIDGAIN:
        return min(total,(start-upper)/2)
    base=F(33,1000)
    # Average the clipped affine kept mass against a measure with
    # atom base/upper at base and density 1/upper up to upper.
    split=min(upper,max(base,start-2*total))
    flat=min(total,(start-base)/2)
    a=(start-split)/2
    b=(start-upper)/2
    return (split*flat+(upper-split)*(a+b)/2)/upper


def moments(row, label, x1, x2, o1, o2):
    """The selected prefix is obtained at W/F >= ON."""
    h, j, f, g, A = row.b, row.c, row.f, row.g, row.A
    _,_,EPS,TOP,SPL,ON,_ = label.terms
    omitted = plus(h*x1-(o1-ON)/2)
    retained = second_ramp(label,j*x2,o2)
    peak, mean_mass, var = first_constants(h,SPL)
    first = f*(x1*mean_mass - peak*omitted - TOP*var/(4*EPS))
    second = ZERO if label.v<MIDGAIN else min(g,(g-A)/SPL)*retained
    return first+second


@cache
def integrated_data(h,width,sig,q,epsilon,cap):
    result=[]
    k=3/(2*width)
    slope=2/width+2*k*sig
    for n in (40,65,90,120,150,175):
        a=F(n,1000)
        if a>=min(width/2,h): continue
        boundary=min(width/2,h)
        y,z=2*a/width,2*boundary/width
        mt=(boundary-a)*(y+z)/2+h-boundary
        excess=(boundary-a)*(y*y+y*z+z*z)/3+h-boundary-mt**2/(h-a)
        base=excess+slope**2*a**3/12
        upper=sig+min(1,1-a*(slope-2*k*q))/k
        weight=(h-a)*a/h
        rem=epsilon-k*cap*weight
        require(rem>0 and excess>=0 and 2*weight<=min(h,width),'prefix split')
        result.append((a,mt,base,upper,weight,cap/(4*rem),slope*a/2,k))
    return result


def first_choices(row,label,mu,x2,o1,o2):
    yield moments(row,label,mu,x2,o1,o2)
    if label.v<=MIDGAIN:
        return
    r=label.r
    _,_,epsilon,cap,width,on,_=label.terms
    h=row.b
    sig=row.Q/row.k
    require(6*label.eta*sig<=1 and 3*(r/(1-r)+label.v/r)<=2
            and (sig+width/F('1.5'))*label.eta*(1-r)<=r,'slope margins')
    require(F('1e-12')>=400*MESH,'prefix window')
    s=min(width,h)/2
    end=min(width/2,h)
    rest=h-s
    lower,upper=2*s/width,2*end/width
    # Integrate the ramp after s and the subsequent constant part.
    raw=(end-s)*(lower+upper)/2+h-end
    norm=(end-s)*(lower**2+lower*upper+upper**2)/3+h-end
    mean=raw/rest
    centered=norm-raw*mean
    v=s*rest/h
    keep=second_ramp(label,row.c*x2,o2)*min(row.g,(row.g-row.A)/width)
    gone=plus(h*mu-(o1-on)/2)
    for slope in map(F,('2','4','6','-1.5')):
        def level(t):
            return (2*t+slope*(sig*(1-2*t)-o1+2*t*mu)-abs(slope)/10**12)/width
        C=min(1,level(0),level(s))
        var=centered+v*((1-mean)**2+plus(mean-C)**2)
        assertive=epsilon-cap*plus(-slope)*v/width
        require(assertive>0 and centered>=0,'prefix rate')
        cost=3*var+(s*mu*slope/width)**2*s*(3-2*s/h)
        yield keep+row.f*((raw+s*C)*mu-gone-cap*cost/(4*assertive))


    for a,mt,base,U,d,rate,half,k in integrated_data(h,width,sig,r/(1-r),epsilon,cap):
        p0=min(o1,U)-F('1e-12')
        center=half-k*(sig+2*mu*a)
        dev=max(0,center+k*U-mt/(h-a),mt/(h-a)-center-k*p0)
        uncentered=mt+a*(half+k*(p0-sig-mu*a))
        yield keep+row.f*(mu*uncentered-gone-rate*(base+d*dev**2))


def sign_term(a, b, length, width, Q, rate, prediction):
    """The hinge chord has values a,b on the active prefix of length width.

    Integration of min(s,t)-st/length over that square gives
    width**3/3-width**4/(4*length). Half-centering costs one quarter
    of this. The crossing improvement uses the full interval only.
    """
    if prediction is not None:
        require(width == length, 'conditional forecast outside full interval')
        if prediction < 0:
            a, b = b, a
        split = abs(prediction)*length
        m = a+(b-a)*split/length
        def bump(z):
            return Q*(z-z*z/(2*length))**2/(2*rate)
        first, second = bump(split), bump(length-split)
        base=Q*(first*split + area(a-first, m-first, split)
                  + area(m+second, b+second, length-split))
        return min(base,fs.mass(a,b,prediction,length,Q,rate))
    norm = width**3*(F(1, 3)-width/(4*length))
    price = Q*area(a, b, width) + Q**2*norm/(4*rate)
    if width == length and a*b < 0:
        A = Q*width*abs(a-b)/2
        B = Q**2*width**3/(4*rate)
        if A > B:
            p = a/(a-b)
            u = p*(1-p)
            tangent = 2*B*u*(1-2*p)
            price -= plus(B*u*u-tangent*tangent/(4*A-2*B))
    return price


def head_function(Fi, A, length, rate, row, label, setting=None):
    """Return the head bound, taking the initial W/Fi and the mean c."""
    if row.v < MIDGAIN: return low_head(Fi,A,length,rate,row,label,area,change,sign_term)
    k, Q = row.k, row.Q
    eta = label.eta
    zeta = 1-k-eta
    require(zeta > 0 and rate > 0 and 0 <= A <= Fi, 'head domain')
    gap = label.bounds(ZERO)[1]/zeta
    width = min(length, A/(2*Fi))
    lastA = A-2*Fi*length
    intercept = area(A, lastA, length)
    sigma = Q/k
    def evaluate(start, mu, prediction=None):
        finish = start-2*length*mu
        a = start-sigma*A/Fi
        b = start-2*width*mu-sigma*plus(lastA)/Fi
        end = finish-sigma*plus(lastA)/Fi
        quadratic = (eta*change(start, finish)
                     + zeta*change(start-gap, finish-gap)
                     + k*change(a, end))/4
        # When the active prefix is short, b is the intermediate
        # endpoint. The last negative square still uses end.
        return (mu*intercept + Fi*(quadratic + zeta*length*gap*mu
                + (fs.bound(a,b,length,width,Q,rate,mu,setting,area) if setting else
                   common2(prediction,start,mu,length,Q,rate,((sigma,k),(ZERO,ZERO)))
                   if isinstance(prediction,tuple) else sign_term(a,b,length,width,Q,rate,prediction))))
    return evaluate


def triangle(q, x, z):
    """Integral of [z-2ws]+ up to RT, then [z-2bs]+ above RT.

    The first area is a trapezoid or triangle, the second a triangle.
    Both integrands are convex since w(x) is concave.
    """
    b = 1+q*x
    w = min(1+q*q+(x-q)/T, b+(XC-q)*(1/T-q))
    return area(z, z-2*w*RT, RT)+plus(z-2*b*RT)**2/(4*b)


def certify_domain(index, row, low, high, label, S, d, penalty, e, weight, chi, step, discount, auxiliary=False):
    """Independent adaptive interval cover, retaining both branches at a cutoff."""
    r = label.r
    q, L = r/(1-r), (1-r)/r
    f, g, h, j = row.f, row.g, row.b, row.c
    _, CO, EPS, TOP, _, _, _ = label.terms
    first = head_function(f, f, h, r-row.fee-(EPS if discount else ZERO), row, label)
    second = head_function(g, row.A, j, r+row.nu/(g*j), replace(row,k=row.k2,Q=row.Q2,ratio=row.ratio2,share=row.share2), label,fs.params(index))
    # Endpoint gradients of the two heads, in order x1,x2,y.
    ends = ((-h, j*g/f, S/f), (-h, -j, S/g))
    rates = (2*r*f*h, 2*r*g*j+2*row.nu, 2*r*S)
    curvature = tuple(a+(f*b*b+g*c*c)/2 for a,b,c in zip(rates, *ends))
    if label.v>MIDGAIN:
        reserve=F('1.5')*TOP*f*h*min(h,label.terms[4])/label.terms[4]
        curvature=(curvature[0]+reserve,*curvature[1:])

    @cache
    def corner(x1, x2, y, mode):
        x = 2*(h*x1+j*x2)
        slower = g*j*x2+S*y+chi
        K = f*h*x1+slower
        o1, o2 = K/f, slower/g-h*x1
        total = first(o1, x1, mode)+second(o2, x2)
        total -= (h*f*x1*(d+r*x1)+j*g*x2*(d+r*x2)+S*y*(d+r*y))
        total += y*penalty+(row.p+row.omega*y)*(y-x)
        total += (x2-x1)*(row.rho+row.nu*(y-x2))
        shortage = ZERO if row.v<MIDGAIN else plus(row.share*row.K-slower)
        total += x1*(row.fee*plus(K+shortage-row.K)+row.extra*shortage)
        total += chi*((1-r)*(y-q)+LOW_COST-x/2-y/5)+step
        z = S*y-x/2
        total += (1-weight)*triangle(q, x, z)+weight*triangle(q, x, z+e/weight)
        total += (XC-q)*(RT/T)**2*plus(x-T)
        if discount:
            values=[]
            if label.v>MIDGAIN:
                cost=label.bounds(ZERO)[1]
                s=cost/(1-row.k2-label.eta)
                require(0<s<F(33,1000) and g*cost<F(3,100),'signed suffix range')
                selected=g*suffix_area(o2-2*j*x2,2*j*x2,s)/2
                terms=[(l,selected*bonus) for l,bonus in suffix_pieces(label)]
            for num,earned in enumerate(first_choices(row,label,x1,x2,o1,o2)):
                loss=CO*S*y-earned
                if num<5:values.append(total+TOP*plus(loss))
                if label.v>MIDGAIN:values.append(total+max(l*loss-debit for l,debit in terms))
            if auxiliary:
                gap=plus(row.share*row.K-slower-(F(9,100) if index<=63 else F(11,200)))
                difference=x1*(row.fee*(plus(K-row.K+(F(47,250) if index<=63 else F(9,50))+gap)-plus(K+shortage-row.K))
                              +row.extra*(gap-shortage))
                return tuple(values)+tuple(value+difference for value in values)
            return tuple(values)
        return (total,)

    count = depth = 0
    upper = None
    choices=fs.regions2(index,q,L)
    if row.v<MIDGAIN or 40<=index<=64: # Select bands here
        choices=ranges(q,L,low,high,row,S,chi,r,row.v<MIDGAIN,r-row.fee-(EPS if discount else ZERO),
                       M=8 if row.v<MIDGAIN else 4,alpha=F(1) if row.v<MIDGAIN else F('.35'))
    for span, mode in fs.split(index,choices):
        corner.cache_clear()
        stack = [(((q,L),span,(low,high)),0)]
        while stack:
            box, level = stack.pop()
            corners = [corner(*xyz, mode) for xyz in product(*box)]
            value = min(max(v[j] for v in corners) for j in range(len(corners[0])))
            gaps = [a*(v-u)**2/8 for (u,v),a in zip(box,curvature)]
            bound = value+sum(gaps)
            if bound <= -MARGIN:
                count += 1
                upper = bound if upper is None else max(bound,upper)
                depth = max(level,depth)
                continue
            require(level < 65 and all(min(v) <= -MARGIN for v in corners),
                    ('unproved box', index, mode, box, ceil(value*10**9)))
            axis = gaps.index(max(gaps))
            u, v = box[axis]
            for ends in pairwise((u,(u+v)/2,v)):
                stack.append((box[:axis]+(ends,)+box[axis+1:],level+1))
    corner.cache_clear()
    return count, depth, upper


def security(low, high, enabled):
    if not enabled:
        require(low >= F('.44998'), 'security overlap')
        return ZERO, ZERO
    for cutoff, amount in zip(('.29','.33','.37','.41','.435','.445'), (50,100,200,400,800,1600)):
        edge = F(cutoff)
        require(not low < edge < high, 'unresolved security step')
        if high <= edge:
            return F(1,amount), F({400:9,800:42,1600:28}.get(amount,0),10**6)
    return ZERO,ZERO


def charge(label, S, raw, discount):
    """128 upper rectangles in weighted time, including the case raw>=0."""
    if raw >= 0:
        return S*label.bounds(ZERO,discount)[1]
    return (S/STEPS)*sum(label.bounds(-raw/(1+2*S*j/STEPS)**2,discount)[1]
                         for j in range(1,STEPS+1))


def validate_constants(r, gamma, guard, S, H):
    q, L = r/(1-r), (1-r)/r
    m, length = 1-gamma, HALF-gamma
    require(0 < 2*r < 1 and 1 < L < 5 and F(1,4) <= gamma < HALF, 'domain')
    require(1/(4*gamma**2) <= 4 and 1/(2*gamma**3) <= 32, 'weights')
    require(q <= XC <= L and q <= T <= L and 0 <= RT <= S*T, 'triangle parameters')
    b = F(".02525")
    require(3*q+H <= 1 and (1+2*b)**2-1 <= 2*q*q, 'shift')
    partitions=(q,)+tuple(map(F,('.29','.33','.37','.41','.435','.445')))+(L,)
    require(all(x<y for x,y in pairwise(partitions)),'security intervals')
    for i,(x,y) in enumerate(pairwise(partitions)):
        first,fee=security(x,y,True)
        for a,b in pairwise(partitions[i+1:]):
            second,_=security(a,b,True)
            cross=length*r*first-r*second/2
            save=(first-second)*(a-y)*(1-r-F(1,5))*S/length
            require(second<=first and cross<=save+fee,'security payment')
    B = 2**62
    D0 = F(15,B)+F(10,10**19)
    prob = F(1,B)+4*(D0+10*MESH)/(S*guard)
    require(m % MESH == 0 and m/MESH >= 10**38 and F(1,4) % MESH == 0, 'mesh')
    err = 500*D0+F(5000,B)+8000*MESH+2000*(prob+F(1,B))
    require(err < F(8,10**9) < MARGIN, 'error budget')
    return err


def main():
    require(len(argv) == 16, __doc__)
    r, gamma, small, medium, large, sigma, xi1, xi2, guard, H, D, y0, y1, e1 = map(F,argv[2:])
    S, d = 1/(4*gamma)-HALF, r*(1+gamma)
    q, L = r/(1-r), (1-r)/r
    require(guard > 0 and 0 < e1 <= D <= H <= 1 and q < y0 < y1 < xi2+guard, 'tail cutoffs')
    require(xi1-guard == F('.44998') and xi1+guard == F('.45') and y0 == F('.45'), 'security joins')
    error = validate_constants(r,gamma,guard,S,H)
    gains = (small,medium,MIDGAIN,large)
    labels = [History(r,v,s) for v,s in zip(gains,(F('.48'),F('.515'),MIDREF,sigma))]
    require(all(i < j for i,j in pairwise(gains)), 'gain order')
    require(labels[0].bounds(ZERO)[1] <= LOW_COST, 'security history')
    check_discount(labels[1])
    check_discount(labels[2])
    check_discount(labels[3])
    transitions = [xi1,F('.62999'),xi2]
    require(all(i < j for i,j in pairwise([q]+[x+s for x in transitions
                                             for s in (-guard,guard)]+[L])), 'guard coverage')
    table = [Line(*map(F,text.split())) for text in Path(argv[1]).read_text().splitlines()
             if text.strip() and not text.lstrip().startswith('#')]
    print('Middle discount',*MIDDLE)
    print('Discount LAM CO EPS TOP SPL ON KC ET',LAM,CO,EPS,TOP,SPL,ON,KC,ET)
    print('r',r,'gamma',gamma,'gains',*gains,'upper rectangles',STEPS,'error',error,'margin',MARGIN)
    print('band  price_leaves  boxes  depth  ceil(upper * 10^9)')
    stage = prices = cells = deepest = 0
    worst = None
    low = q
    payments = {}
    for i,row in enumerate(table,1):
        require((row.u == 0) == (i == len(table)), ('upper endpoint',i))
        high = row.u or L
        intercept = row.p+(HALF-gamma)*plus(row.raw)
        def multiplier(y):
            return r*y-(intercept+row.omega*y)/S
        if row.v != gains[stage]:
            require(i > 1 and stage < 3 and row.v == gains[stage+1], ('gain transition',i))
            a = transitions[stage]
            require(prev_low <= a-guard and low == a+guard <= high, ('guard interval',i))
            require(intercept == prev_intercept and row.omega == prev_slope, ('guard prices',i))
            low, stage = a-guard, stage+1
        label = labels[stage]
        hi_label = stage == 3
        require(not hi_label or row.Q>q+F('.042'),'high price eligibility')
        discounted = stage >= 1
        require(low < high <= L and 0 < row.f <= 3 and 0 < row.g <= 3, ('band range',i))
        require(0 < row.b < HALF and row.b % MESH == 0 and 0 <= row.A <= row.g, ('head split',i))
        require(q < row.k < 1-label.eta and row.k <= r*(q+row.v)/(r*q+row.v), ('kappa',i))
        require(not discounted or (row.k <= label.terms[-1] and min(row.f,row.g) >= F('.1')
                                    and row.fee+label.terms[2]<r), ('discount cap',i))
        require(0 < row.Q <= q+row.v*min(1,row.Q/(row.k*label.sigma))
                and row.Q*label.eta*L <= row.k, ('hinge',i))
        require(0 <= row.fee < r and row.nu >= 0 and row.omega == 0, ('variance or slope',i))
        require(0 <= row.ratio <= 1 and 0 <= row.share <= 1 and row.extra >= 0, ('mixing',i))
        if i > 1:
            require(intercept <= prev_intercept and plus(-row.raw) >= plus(-prev_raw), ('monotonicity',i))
        chi, step = security(low, high, stage == 0)
        require((HALF-gamma)*chi <= gamma*q*(S+HALF-row.raw), ('anchor absorption',i))
        # Record the largest b-value at each shared boundary.
        for threshold in (y0,y1,xi2+guard):
            if low <= threshold <= high:
                b = multiplier(threshold)
                payments[threshold] = max(b,payments.get(threshold,b))
        if (i-1)%workers!=rank:
            prev_intercept,prev_slope,prev_raw,prev_low=intercept,row.omega,row.raw,low
            low=high
            continue
        def rebate(y):
            return min(D,r*plus(y-y0)**2/y,e1+r*plus(y-y1)**2/y)
        if row.raw < 0:
            require(hi_label and low > xi2+guard, ('negative tail',i))
            check_fold(label,r)
            unit=label.bounds(ZERO,True)[1]
            nodes=[1-F(i,32)*(1-4*gamma**2) for i in range(33)]
            for a,b in pairwise(nodes):
                missing=unit-label.bounds(-a*row.raw,True)[0]
                factor=(2+3*b*S/(HALF-gamma))/5
                for threshold,leak in ((y0,rebate(high)),(y1,plus(rebate(high)-e1)),(xi2+guard,ZERO)):
                    gap = multiplier(low)-payments[threshold]
                    require((low-threshold)*gap*factor >= low*(missing+a*leak), ('lag separation',i,threshold))
        penalty = charge(label,S,row.raw,discounted)+(HALF-gamma)*plus(row.raw)
        require(q < row.k2 and (stage<2 or row.k2<=row.k) and row.Q2>0 and row.Q2*label.eta <= q*row.k2
                and row.Q2 <= q+row.v*min(1,row.Q2/(label.sigma*row.k2)),('second',i))
        cut=F('.051')
        if hi_label:
            require(F('.77')<=row.Q/row.k<=row.Q2/row.k2<=1,'high slopes')
            slope=label.theta(cut)/(q+cut)+cut*(large-r*q-2*cut)/(q*label.sigma*r*(q+cut))
            require(max(MIDGAIN, (large-r*q)/2)<=cut<=large and slope<=-CO*LAM,'derivative')
        if stage==1:
            require(row.k+row.ratio<=label.terms[-1] and not chi and row.raw>=0, 'second label cap')
        if stage<2:
            require(row.ratio2>0 and row.share2>0,'pair')
            n=low_price(label,row,gamma,H*rebate(low)/D,rebate(low),chi)
        else:
            n = check_price(r,gamma,S,high,row.f,row.g,row.k,row.Q,plus(row.raw),row.K,row.fee,row.b,
                        H*rebate(low)/D,rebate(low),chi,row.ratio,row.share,row.extra,row.k2,row.Q2,cut,low)
        e = ZERO if high <= y0 else e1 if high <= y1 else D
        auxiliary=hi_label and sum(t.v==large for t in table[:i])<=18
        if auxiliary:
            kref=row.K-(F(47,250) if i<=63 else F(9,50))
            mref=row.K*row.share-(F(9,100) if i<=63 else F(11,200))
            require(kref>0 and 0<=mref<=kref,'auxiliary price')
            n+=check_price(r,gamma,S,high,row.f,row.g,row.k,row.Q,plus(row.raw),kref,row.fee,row.b,
                        H*rebate(low)/D,rebate(low),chi,row.ratio,mref/kref,row.extra,row.k2,row.Q2,cut,low)
        count,depth,bound = certify_domain(i,row,low,high,label,S,d,penalty,e,D/H,chi,step,discounted,auxiliary)
        print(i,n,count,depth,ceil(bound*10**9),flush=True)
        cells += count
        prices += n
        deepest = max(deepest,depth)
        worst = bound if worst is None else max(bound,worst)
        prev_intercept, prev_slope, prev_raw, prev_low = intercept, row.omega, row.raw, low
        low = high
    require(stage == 3 and low == L and worst <= -MARGIN, 'incomplete cover')
    print('PASS' if workers==1 else 'SHARD', prices, 'price leaves,', cells, 'boxes, max depth', deepest)
    print('largest upper bound times 10^9 rounded up', ceil(worst*10**9))


if __name__ == '__main__':
    main()
