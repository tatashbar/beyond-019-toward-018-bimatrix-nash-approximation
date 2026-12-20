"""Independent finite check. CPython 3.12+, standard library, no assertions.

Data: Wu & Peng, 18 Dec 2026, table 1, columns t*,f*,d*,k*,p*,rho*,
commit ca769579d467e4548ca029cb56bf7c0e7779d912. Add the modified
centering of the fast intervals in bands 11 through 24.
"""
from fractions import Fraction as Q
from itertools import product
from functools import cache
from pathlib import Path
from sys import argv

original = argv[1:] == ["--original"]
if argv[1:] and not original:
    raise ValueError("Expected empty argument list or --original")
r = Q(193799,10**6) if original else Q(31, 160)
m = Q(3709,5000)
g = 1-m
q = r/(1-r)
L = 1/q
S = 1/(4*g)-Q(1,2)
b = Q(1,4)
d = r*(1+g)
margin = Q(1,50000) if original else Q(1,10**6)
B = 2**44
K = 3709*10**20
h = m/K

def need(test, msg):
    if not test:
        raise ArithmeticError(msg)

def pp(t):
    return max(t,Q(0))

def chord(a,c):
    # Integral on a segment of length 1/4 of the positive part.
    if a == c:
        return b*pp(a)
    return b*(pp(a)**2-pp(c)**2)/(2*(a-c))

def extra(a,c,case):
    # Case 0 uses h=1/2 everywhere. Case 1 uses h=0.
    # Case 2 uses h=1,0. Case 3 uses h=1,1/2.
    z = q/(128*r)
    if case == 0:
        return chord(a,c) + q/(3072*r)
    if case == 1:
        return chord(a+z,c+z)
    f = Q(7,10) if case==2 else Q(1,2)
    split = (1-f)*a+f*c
    left = chord(a-z,split-z)+z*b
    right = extra(split,c,1 if case==2 else 0)
    return f*left+(1-f)*right

def verify(i,row,y0,prev):
    top,base,diff,k,offset,rho = row
    y1 = Q(top,1000) if top else L
    F,G = (Q(base+j*diff,1000) for j in (1,-1))
    heads = [(F,F),(G,(3*G-F)/4)]
    cap = Q(k,10000)
    sigma = q/cap
    delta = pp((2-F-G)/4)
    omega = Q(9,100) if i<=5 else Q(0)
    def psi(y):
        return Q(offset,10000)+omega*y
    need(q<=y0<y1<=L and q<cap<1 and 0<F<=3 and 0<G<=3, row)
    need(0<=omega<=r*S and delta<=prev[0] and psi(y0)<=prev[1], row)
    need(q<cap/r-1<L, row)

    @cache
    def area(v):
        return sum(chord(A-v,A-f/2-v) for f,A in heads)+(m-2*b)*pp(delta-v)
    def length(v):
        return sum(min(b,pp(A-v)/(2*f)) for f,A in heads)+(m-2*b)*(delta>v)
    def find_price(lo,hi):
        alpha = r*(1+1/hi)
        beta = r*(1+lo)
        A = 1-alpha
        U = alpha-sigma*beta
        need(0<U<=alpha<=1 and beta<=cap, (row,lo,hi))
        t = alpha/U
        const = A-g*r
        # Only a witnessed price is needed. The right derivative locates
        # candidates. Accept only after direct exact evaluation of the bill.
        low,high = Q(0),Q(3)
        for _ in range(24):
            p = (low+high)/2
            if const-A*length(p)-alpha*length(t*p) < 0:
                low = p
            else:
                high = p
        for p in (low,high,delta,delta/t):
            if 0<=p<=3 and const*p + A*area(p) + U*area(t*p) <= (1-q)*area(Q(0)):
                return 1
        need(hi-lo>Q(1,2**32),('price',i,lo,hi))
        mid = (lo+hi)/2
        return find_price(lo,mid)+find_price(mid,hi)
    dual = find_price(q,cap/r-1)

    @cache
    def upper(X,Y,y,mode):
        x = (X+Y)/2
        value = (m-2*b)*delta*y-S*y*(d+r*y)+pp(S*y-x/2)**2/(4*(1+q*x))
        value -= psi(y)*(x-y)+Q(rho,10000)*(X-Y)
        starts = (X*b+(G*Y*b+S*y)/F, (Y-X)*b+S*y/G)
        for j,((f,A),u,o) in enumerate(zip(heads,(X,Y),starts)):
            e = o-u/2
            a = o-sigma*A/f
            c = e-sigma*(A/f-2*b)
            case = 3 if j==1 and mode else mode
            value += u*chord(A,A-f/2)-f*u*(d+r*u)*b
            value += f*b*((1-cap)*(pp(o)**2-pp(e)**2)+cap*(pp(a)**2-pp(c)**2))
            value += f*q*extra(a,c,case)
        return value

    bend = (r*F/2+(F+G)/32, r*G/2+(G**2/F+G)/32, 2*r*S+S**2*(1/F+1/G)/2)
    def cover(box, mode, depth=0):
        costs = [a*(x1-x0)**2 for a,(x0,x1) in zip(bend,box)]
        value,point = max((upper(*p,mode),p) for p in product(*box))
        if value+sum(costs)/8<=-margin:
            return 1,depth
        need(value<-margin and depth<70,('box',i,mode,point,value))
        axis = costs.index(max(costs))
        a,c = box[axis]
        center = (a+c)/2
        left,right = (cover(box[:axis]+[pair]+box[axis+1:],mode,depth+1)
                      for pair in [(a,center),(center,c)])
        return left[0]+right[0],max(left[1],right[1])
    if not original and 11<=i<=24:
        split=Q(19,20)
        need(q<split<L,'split')
        cases = [(1,(q,split)),(2,(split,L))]
    else:
        cases = [(0,(q,L))]
    runs = [cover([(q,L),interval,(y0,y1)],mode) for mode,interval in cases]
    return y1,(delta,psi(y1)),(dual,sum(a for a,b in runs),max(b for a,b in runs))

def main():
    error = 200*(Q(15,B)+Q(10,10**10))+Q(2000,B)+3000*h
    need(error<margin and K>=10**20 and b%h==0,'window')
    need(0<r<Q(1,2) and L<5 and 0<S<Q(1,2) and b/g**2<=4 and 2*b/g**3<=32,'scales')
    lines = Path(__file__).with_name('bands.txt').read_text().splitlines()
    y,prev = q,(1,1)
    counts = []
    print('band price_intervals boxes depth')
    for i,line in enumerate(lines,1):
        y,prev,stats=verify(i,list(map(int,line.split())),y,prev)
        counts.append(stats)
        print(i,*stats,flush=True)
    need(y==L and len(counts)==28,'domain')
    a,c,z = zip(*counts)
    expected = (1387,2941,15) if original else (2305,3047,17)
    need((sum(a),sum(c),max(z)) == expected, 'totals')
    print('PASS',r,'intervals',sum(a),'boxes',sum(c),'depth',max(z),'error',error,'<',margin)
if __name__=='__main__':
    main()
