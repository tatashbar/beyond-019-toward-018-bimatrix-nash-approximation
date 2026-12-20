"""Exact differential test. Run beside the two pricing modules."""
import random
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import newprice as one
import price_sec as two
rng=random.Random(71838131)
def draw(a,b): return F(rng.randint(a,b),1000)
r=F('.18630')
gamma=F('.2617')
q=r/(1-r)
length=F(1,2)-gamma
full=two.tail_grid(q,length,F(0))
for i in range(310):
    b=draw(80,381)
    f,g=draw(730,1370),draw(830,1200)
    A=(1-b)*g-b*f
    if A<0: g=f
    A=(1-b)*g-b*f
    seg=(((1-2*b)*f,f,f),(max(F(0),A-2*g*(F(1,2)-b)),A,g))
    lo=q if i%15==0 else draw(325,901)
    hi=lo if i%13==0 else lo+draw(0,10)
    t1=draw(0,255)
    t2=t1*draw(0,1000) if i%4 else t1
    h=(t1-t2)*b*f
    lam=h+draw(0,123)
    Q=draw(230,310)
    Q2=draw(240,319)
    s=draw(740,840)
    s2=s+draw(0,80)
    chi=F(0) if i%9 else draw(0,20)
    H=0 if chi else draw(0,65)
    cap=H*draw(0,1000)
    M=draw(320,600)
    raw=F(1,2)-b*f-(F(1,2)-b)*g
    delta=max(F(0),raw)
    neg=max(F(0),-raw)
    c=F(0) if i%11==0 else draw(123,441)
    # Vary the tail weight on negative-coefficient rows.
    t3=t2*draw(0,1000) if i%2 and neg and not chi else t2
    fixed=t3+(1-t3)*draw(0,110) if i%4==3 else t3
    X,Y=draw(300,400),draw(403,550)
    H3=h+(t2-t3)*(b*f+(F(1,2)-b)*g)
    lam+=H3-h
    price=one._bill(r,q,gamma,Q,s,lo,hi,seg,delta,H,cap,chi,b,M,Q2,s2,neg,c,lam,t1,t2,t3,X,Y,fixed)
    T=1-r*(1+1/hi)
    T0=1-r*(1+1/lo)
    beta=r*(1+lo)
    refseg=[(l,u,2*F0) for (l,u,F0) in seg]
    A1=(t1-t2)*M+(t2-t3)*X
    A2=(t2-t3)*X
    ref=(T-r*gamma)*lam+hi*T*(b*A1+(F(1,2)-b)*(t2-t3)*Y)
    ref+=two.certified_heads(r,q,Q,s,T,beta,lam+lo*A1,t1,F(0),refseg[:1])
    ref+=two.certified_heads(r,q,Q2,s2,T,beta,lam-h+lo*A2,t2,h,refseg[1:])
    grid=tuple(max(F(0),v-chi) for v in full)
    ref-=two.certified_debit(lam-H3,t3,delta,T0,lo,length,H,cap,grid,H3,neg,c,fixed)
    if type(price)!=F or type(ref)!=F or price!=ref: raise ArithmeticError((i,price,ref))
print('PASS 310 exact differential tests for the two price formulas')
