import os,sys
from fractions import Fraction as F
r=F(sys.argv[1]);q=r/(1-r)
rows=[list(map(F,line.split())) for line in open('seed.txt').read().splitlines()]
for l in sys.argv[2:]:
 for line in open(l):
  if line.startswith('row '):
   _,i,*raw=line.split()
   rows[int(i)-1]=list(map(F,raw))
for i,row in enumerate(rows):
 v=F(os.getenv('V','.045'));s=F(os.getenv('SIG','.66'))
 row[11]=v
 for j in [3,16]:
  if 'DK' in os.environ:row[j]-=F(os.getenv('DK'))
  k=row[j]
  row[8 if j==3 else 17]=min(q+v,q/(1-v/(k*s)))
 print(*row)
