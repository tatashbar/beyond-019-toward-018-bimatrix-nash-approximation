"""Third computation of the shift by direct integration of a clipped density."""
from fractions import Fraction as F
import mixed,price_alt
r=F(1889,10000)
q=r/(1-r)
b=F(13,500)
length=F(4831,20000)
T=(1+2*b)**2-1
first,prefix=mixed.table(q,length/128)
second=price_alt.tail_grid(q,length)
if not (T<=2*q*q and len(first)==len(second)==128):
    raise ArithmeticError("bad shift parameters")
for j in range(128):
    t=j*length/128
    s=1/(4*(F(1,2)-t))-F(1,2)
    cross=max(F(0),((1+2*s)/(1+2*b)-1)/2)
    def primitive(a):
        return -(1+2*s)**2/(2+4*a)-a
    area=cross*T+primitive(s)-primitive(cross)
    phi=4*q*s*s+(1/q-q)*area
    if not (0<=phi<1 and first[j]==second[j]==phi and prefix[j+1]-prefix[j]==phi):
        raise ArithmeticError(("grid mismatch",j))
print("PASS. All 128 shift ordinates match direct integration.")
