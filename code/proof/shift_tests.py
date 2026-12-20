"""Finite regression tests for the optional tail refinement. Standard library only.

The manuscript gives the general analytic proof. For each sampled parameter
tuple the tests below cover all W, X, Y, Xhat and Yhat by piecewise linearity.
"""
from fractions import Fraction as F
from itertools import product


def need(test):
    if not test:
        raise ArithmeticError("shift or price identity failed")


def pos(t):
    return max(F(0), t)


def shift(q, gamma):
    b0 = F(13,500)
    cap = (1+2*b0)**2-1
    need(cap <= 2*q*q and q+2*b0/q < 1)
    values = []
    for i in range(129):
        l = (F(1,2)-gamma)*i/128
        s = l/(1-2*l)
        cross = pos(((1+2*s)/(1+2*b0)-1)/2)
        primitive = lambda x: -(1+2*s)**2/(2+4*x)-x
        integral = cap*cross+primitive(s)-primitive(cross)
        phi = 4*q*s*s + (1/q-q)*integral
        need(phi == 4*q*s*s+2*(1/q-q)*(s*s-pos(s-b0)**2))
        need(0 <= phi < 1 and (not values or phi>=values[-1]))
        values.append(phi)
    return values


if __name__ == "__main__":
    shift(F(1889,8111), F(5169,20000))
    r = F(753,4000)
    q = r/(1-r)
    grid = shift(q,F(2617,10000))
    omega = F(23,65)
    count = 0
    for z in (q, F(1,2), F(1), F(2), 1/q):
        T = 1-r*(1+1/z)
        # Vertices of the square cut along X+Y/z=T.
        box = set(product((F(0), F(1)), repeat=2))
        for x in (F(0),F(1)):
            y = z*(T-x)
            if 0 <= y <= 1:
                box.add((x,y))
        for y in (F(0),F(1)):
            x = T-y/z
            if 0 <= x <= 1:
                box.add((x,y))
        vertices = [(x,y,pos(T-x-y/z)) for x,y in box]
        for tau, P, lam, d, phi in product(
            map(F, ('0','.07','.5','1')), map(F, ('0','.1')),
            map(F, ('0','.01','.1','.32','3')), map(F, ('0','.013','.023')),
            (grid[j] for j in (0,4,64,128))):
            k = (1-tau)*z
            H = d/omega
            t = (1-tau)*P
            b = pos(lam-t)
            old = min(T*b,d,T*k*H)
            new = min(T*b,T*k*phi+d,T*k*(phi+H))
            need(new >= old)
            need(new == T*min(b,k*phi)+min(T*pos(b-k*phi),d,T*k*H))
            price = min(t,lam)+new
            need(price == min(lam,T*lam+(1-T)*t,t+T*k*phi+d,t+T*k*(phi+H)))
            # The exact objective for fixed X,Y after maximizing over
            # Xhat,Yhat is affine between these knots. At -infinity its
            # slope is nonnegative, at +infinity it is at most one.
            for W in (-phi-H,-phi,F(0)):
                residual = (1-omega)*pos(W+phi)+omega*pos(W+phi+H)
                best = tau*(P+pos(W))+max((t-lam)*x+(1-tau)*W*y-lam*loss
                                          for x,y,loss in vertices)
                need(best <= P-price+residual)
            count+=1
    print("PASS. 129 shift values at each of two targets.")
    print("PASS.",count,"price tuples, all W and all four payoff coordinates.")
