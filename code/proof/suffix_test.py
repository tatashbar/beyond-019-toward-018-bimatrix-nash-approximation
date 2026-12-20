"""Compare the two exact signed mass calculations. Pass the checker arguments."""
from fractions import Fraction as F
from itertools import product
from random import Random
import certify as a
import independent_sec as b
hist=b.History(a.r,a.vhi,a.sigma0)
rng=Random(672901)
assert a.cost(a.vhi,F(0))[1]-hist.bounds(F(0))[1] < F('1e-9')
p,q=a.suffix_hull(),b.suffix_pieces(hist)
assert len(p)==len(q)
assert all(abs(x-u)<F('1e-9') and abs(y-v)<F('1e-9') for (x,y),(u,v) in zip(p,q))
n=0
for row in a.DATA:
 if row[11]!=a.vhi:continue
 s=a.cost(a.vhi,F(0))[1]/(1-row[16]-hist.eta)
 for y,x in product([F(0),s/2,s,2*s,F(1)],[F(-1),F(0),s/2,s,s*2,F(1)]):
  for z in [x,x+2*y,F(rng.randint(-15,50),1000)]:
   primary=a.suffix_mass(z,y,s)
   assert primary==b.suffix_area(z-2*y,2*y,s)/2
   assert 0<=primary<=y
   n+=1
print('Signed suffix checks',n,'vertices',len(p))
