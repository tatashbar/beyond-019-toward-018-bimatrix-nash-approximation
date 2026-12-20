"""Exact constants and a diagnostic for the alternative tail bound."""
from fractions import Fraction as F
from pathlib import Path

def need(x):
    if not x:
        raise ArithmeticError("numerical comparison failed")

B = 2**62
h = F(1,10**40)
gamma = F(2617,10000)
S = 1/(4*gamma)-F(1,2)
need(7383*10**36*h == 1-gamma)
D0 = F(15,B)+F(10,10**19)
err = 500*D0+F(5000,B)+8000*h+2000*(F(2,B)+4*(D0+10*h)/(S*F(1,10**5)))
need(err < F(7473,10**12))
print("PASS. Full error in trillionths, ceiling", -(-err*10**12//1))
for r in [F('0.18825'),F('0.18820')]:
    q=r/(1-r)
    b=F(13,500)
    need((1+2*b)**2-1<2*q*q and q+2*b/q+F('.065')<1)
r=F('0.18820')
q=r/(1-r)
a,c,y=map(F,('.8189','.8','1.070001'))
B1=F(Path('failed_01882.txt').read_text().splitlines()[61].split()[-1])
x=2*(B1*a+(F(1,2)-B1)*c)
U=S*y-x/2
H=F('0.065')
om=F(23,65)
base=4*(1+q*x)
def improvement(z):
    z=max(z,0)
    return z*z/base-z*z/(base+2*q*z)
delta=(1-om)*improvement(U)+om*improvement(U+H)
need(F(30113,10**9)<delta<F(30114,10**9))
print("PASS. Change at the .18820 witness, floor in billionths",delta*10**9//1)
