"""Short exact witness checks for the four-row delay example."""
from fractions import Fraction as F

r = F(18630,100000)
q = r/(1-r)
v = F(2,5)
R = [(v,v,v), (0,1,0), (0,0,1), (0,0,0)]
C = [(0,1,0), (0,0,1), (0,1,0), (0,0,0)]

def require(test):
    if not test:
        raise ArithmeticError('witness check failed')

def guarantee(X,Y,p,u,a):
    # A pure witness u at a pure query p. Indices are zero-based.
    require(q<=a<=1/q)
    return min((F(j)-i+a*(max(Y[p])-k))/(1+a)
               for i,j,k in zip(X[p],X[u],Y[p]))

if __name__ == '__main__':
    require(min(R[0])==v>r and all(row[0]==0 for row in R[1:]))
    require(max(C[-1])==0)
    z=F(7,2)
    for p,u in enumerate([1,2,1]):
        val=guarantee(list(zip(*C)),list(zip(*R)),p,u,z)
        require(val==1/(1+z)>r)
    d=F(1,1000)
    a=guarantee(R,C,0,1,F(1))
    b=guarantee(R,C,1,2,F(2))
    require(a==F(3,10) and b==F(1,3))
    # At e1 the first two columns of a normalized dual payoff are
    # 1-w-v*w*(1-u1) <= 1-w-v*w*u2, and
    # w*((1-v)*u2-v*(u3+u4)) <= w*(1-v)*u2.
    require(C[0]==(0,1,0) and R[0]==(v,v,v))
    require(all(row[0]==0 for row in R[1:]))
    require([row[1] for row in R]==[v,1,0,0])
    t=a-4*d
    require(t==F(37,125)>r)
    min_mass=t/(1-v-t)
    require(min_mass==F(37,38))
    require(b-2*(1-min_mass)>r)
    B,N=2**62,10**37-1
    h=F(1,10**40)
    require(1<N<7383*10**36 and h*(N-1+F(B,B-1))<d)
    require(N<10**40//2 and q+F(5,B)<F(44999,100000))
    require(F(12,1000)<r*q and b-2*(1-min_mass+F(12,480))>r)
    print('PASS. First',str(B)+'^'+str(N),'literal rounds fail.')
