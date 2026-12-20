"""Exact independent certification of Google/Cogentic display (4.8).

Python 3.12, standard library. See kite_audit.tex for interpolation proof.
The original manuscript is not needed to run this check.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product

def need(test,msg):
    if not test:
        raise ArithmeticError(msg)
def pp(t):
    return max(t,Q(0))
def gate(z):
    return min(Q(9,5),max(Q(1),(4*z+1)/5))
@cache
def H(z,x,y,band,curved):
    f=gate(z)
    A,B=y+f*x-2*f,y-f*x
    # Exact positive-part integral, including the case of equal endpoints.
    J=((pp(A)+pp(B))/32 if A*B>=0 else max(A,B)**2/(32*abs(A-B)))
    F=(f*x-y)/8+(3*(y+f*x)**2+pp(A)**2-4*pp(B)**2)/(64*f)
    F+=J+pp(y-x)**2/16-(f*x*x+y*y)/10
    K=f*min(1,8*pp(z-Q(7,8)))*(1+min(1,4*pp(y-z)))/128
    L=f/8+(3*(y+f*z)+pp(y+f*z-2*f)+4*pp(y-f*z))/32
    L+=K-pp(y-z)/8-f*z/5
    E=5*f/6144 if band>=2 else Q(5,1536)
    if curved:
        need(band==0,'cubic region')
        E=Q(5,162)*((x+y)/2-Q(1,4))**3
    return F-L*(x-z)-(Q(1,8)-y/80)*(z-y)+E

def cover(band,box,depth=0):
    (z,Z),(x,X),(y,Y)=box
    dz,dx,dy=Z-z,X-x,Y-y
    f,F=gate(z),gate(Z)
    # Bounds on total unfavorable derivative jumps in z and in y.
    a=(y+f*(z-2)<0<Y+F*(Z-2))
    b=(y-F*Z<0<Y-f*z)
    c=(y-Z<0<Y-z)
    e=(y-Z<Q(1,4)<Y-z)
    radius=max(abs(x-Z),abs(X-z))
    # For f=1 the terms involving (y-fz)+ and (y-z)+ cancel identically.
    jz=jy=Q(0)
    if a:
        jz+=Q(2,32)
        jy+=Q(1,32)
    if band>=3:
        if b:
            jz+=Q(4,8)
            jy+=Q(1,8)
        if c:
            jz+=Q(1,8)
            jy+=Q(1,8)
    if band>=2:
        jz+=Q(c+e,16)
        jy+=Q(c+e,16)
    C=(Q(1,4),Q(1,4),Q(4),Q(10),Q(4))[band]
    cost=(C*dz*dz/8+radius*jz*dz/4,
          Q(13,40)*F*dx*dx/8,
          Q(7,20)*dy*dy/8+radius*jy*dy/4)
    high=max(H(*pt,band,False) for pt in product(*box))
    if band==0 and high+sum(cost)>-Q(1,3000):
        high=min(high,max(H(*pt,band,True) for pt in product(*box)))
    if high+sum(cost)<=-Q(1,3000):
        return 1,depth
    need(depth<70,('unresolved',band,box,high))
    axis=cost.index(max(cost))
    lo,hi=box[axis]
    mid=(lo+hi)/2
    A,B=(cover(band,box[:axis]+(child,)+box[axis+1:],depth+1)
         for child in ((lo,mid),(mid,hi)))
    return A[0]+B[0],max(A[1],B[1])

def main():
    knots=(Q(1,4),Q(3,4),Q(7,8),Q(1),Q(2),Q(4))
    n=dep=0
    for band,z in enumerate(zip(knots,knots[1:])):
        count,d=cover(band,(z,(knots[0],knots[-1]),(knots[0],knots[-1])))
        H.cache_clear()
        print(*z,count,d,flush=True)
        n+=count
        dep=max(dep,d)
    K=3*2**56
    need(59*2**50<K,'square root')
    error=Q(6,2**24)+Q(360,2**30)+Q(450,64**20)+Q(16600,K)+Q(600,2**25)
    need(error<Q(1,2**14)<Q(1,3000),'error')
    print('PASS',n,'boxes, depth',dep,'upper -1/3000, error < 1/16384')
if __name__=='__main__':
    main()
