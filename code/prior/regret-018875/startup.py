"""Finite check for the symbolic family with three payoff regimes."""
from fractions import Fraction as F

r, limit, alpha, p, b = map(F, ('.18', '.180007', '.469', '.1801', '.62'))
eps = F(1, 10**6)
cols = ('j','h','l') + tuple('d'+str(i) for i in range(6))
response = {'j':'h','h':'l','l':'h'}
def row(j=0, h=0, l=0, yj=0, yh=0, yl=0):
    R = dict.fromkeys(cols,F(0))
    C = R.copy()
    for t,x,y in zip(cols,(j,h,l),(yj,yh,yl)):
        R[t], C[t] = F(x),F(y)
    return R,C

P = (dict.fromkeys(cols,p),row(yj=1)[1])
U = row(1,'.920','.62',0,'.55','.955')
H = row(0,1,0,0,0,1)
L = row(0,0,1,0,1,0)
Z = row()
fixed = [P,U,H,L,Z]
for t in cols[3:]:
    x = row(yh=1)
    x[0][t] = F(1)
    fixed.append(x)

def stages(regime):
    j,h,l = map(F,('.529','.135','.135') if regime==0 else ('0','0','0'))
    J = F('.707' if regime==2 else '.819')
    top,base = (F('.999'),F('.10')) if regime==2 else (F('.819'),F(0))
    H,L = F('.622'),F('.43')
    def fade(x,u,k):
        return u+(x-u)/2**k
    A = [row(J,H,L,top,1,'.81'),row(J,H,L,base,'.20')]
    for k in range(1,14):
        A.append(row(fade(J,j,k),fade(F('.50'),h,k-1),fade(L,l,k),base))
    A.append(row(j,h,l,base))
    for u,v in A:
        for t in cols[3:]:u[t]=F(".135")
    return A

def check(ok):
    if not ok:raise ArithmeticError('failed check')

def main():
    check(F(1,10**8)*(4+F(64,2**20-1))<eps)
    q = limit/(1-limit)
    check(q<F('.4')<b<F('.9')<F('1.132')<2<F('4.4')<1/q)
    check(F('.069') < r*(b-q))
    A = sum((stages(i) for i in range(3)),[])
    rows = fixed+A
    check(min(U[0][t]-p+1-P[1][t] for t in cols)/2 == F(".40995"))
    check((A[15][0]['j']-p)/F("1.4") < F(".25"))
    check(p>limit and 6*p>1 and max(Z[1].values())==0)
    check(all(sum(u[t] for t in cols[3:]) <= 1 for u,v in rows[1:]))
    check(all(max(u[t] for u,v in rows)==1 for t in cols))
    cuts = [v[response.get(t,'h')]-v[t]+z*(1-u[t])-r*(1+z)
            for u,v in rows for t in cols for z in [F('4.4') if t=='l' else F(2)]]
    second = [U[0][t]-u[t]+b*(1-v[t])-r*(1+b) for u,v in A for t in cols]
    check(min(second)==F('.00162') and min(cuts)==F('.003'))
    print('secondary, transposed',min(second),min(cuts))
    primary = []
    G1,G2 = F('.282'),F('.165')
    for regime,x,tests in [(0,F('.4'),[1,1-alpha,G1]),(1,F('1.132'),[G1,G2]),(2,F('.90'),[G2,0])]:
        A = stages(regime)
        for G in tests:
            t0=min(1-G,alpha)
            M=G+t0*A[0][1]['j']+(1-G-t0)*A[-1][1]['j']
            ms=[]
            for i,(u,v) in enumerate(A):
                w,c=A[i-1]
                for t in cols:
                    X=G*P[0][t]+t0*max(u[t],w[t])+(1-G-t0)*A[-1][0][t]+eps
                    Y=G*P[1][t]+t0*max(v[t],c[t])+(1-G-t0)*A[-1][1][t]+eps
                    ms.append(u[t]-X+x*(M-Y)-r*(1+x))
            print('regime',regime,'G',G,'min',min(ms))
            primary.extend(ms)
    check(min(primary)==F(331719,20480000000))
    check(min(primary)>(limit-r)*F('2.132'))
    check(min(second)>(limit-r)*(1+b) and min(cuts)>(limit-r)*F('5.4'))
    print('PASS, all regimes and all anchor masses. Minimum primary surplus at .18',min(primary))
if __name__=='__main__':
    main()
