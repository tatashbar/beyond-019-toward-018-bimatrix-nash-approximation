from fractions import Fraction as F
from pathlib import Path
from sys import argv
r=F(1889,10000)
q=r/(1-r)
S=F(5000,5169)-F(1,2)
def decimal(a):
    if a==0:return '0'
    if a<0:raise ValueError('negative value')
    for i in range(19):
        t=a*10**i
        if t.denominator==1:
            t=str(int(t)).zfill(i+1)
            return (t[:-i]+'.'+t[-i:]).lstrip('0') if i else t
    raise ValueError('nondecimal entry')
def need(b):
    if not b:raise ValueError('coefficient or table mismatch')
data=Path('bands.txt').read_text().splitlines()
need(len(data)==51)
b_star=F(13,500)
need((1+2*b_star)**2-1 <= 2*q*q and q+2*b_star/q < 1)
out=[]
for i,line in enumerate(data,1):
    u,f,g,k,p,rho,nu,omega,Q,K,C,V=map(F,line.split())
    need(V==F(17 if i<=13 else 73,1000))
    if i in (13,14):
        need(p+F(4831,20000)*max(0,(2-f-g)/4)==F('.10782873'))
    need(omega==F(870 if i<=6 else 865 if i<=8 else 0,10000))
    expected=[F('.19889427'),F('.20395133'),F('.208517'),F('.23240508'),q-F('.00001'),q-F('.00001')]
    target=min(q+V,q/(1-V/(k*F('.875'))))
    need(Q==(expected[i-1] if i<=6 else target))
    b,c=(125,31) if i<=3 else ((135,55) if i<=13 else ((132,58) if i<=19 else (161,50)))
    need(C==F(c,10000))
    need(K==(f+g)*F(b,400)+S*(u or 1/q))
    if i in (4,14,20):out.append(r'\midrule')
    out.append(' & '.join([str(i),decimal(u) if u else '$L$']+[decimal(t) for t in (f,g,k,p,rho,nu)])+r' \\')
table='\n'.join(out)+'\n'
if argv[1:]==['--write']:Path('rows.tex').write_text(table)
need(table==Path('rows.tex').read_text())
print('PASS. All 51 printed bands, gains, caps, fees and slopes agree.')
