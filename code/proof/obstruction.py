"""Rational supporting planes at a constant triple. Independent of bands.txt except membership check."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
a=F(1,2)
r,G,y,k,t,sl,v,fu,gu,cm=map(F,('.186','.2617','.435','.482','.547','.308','.001','.91','.985','.02'))
S=1/(4*G)-a
Q=r/(1-r)+v
s=Q/k
wh=(Q-t*sl)/(s-sl)
assert 0<sl<s and 0<wh<t<1
terms=((0,1-t),(sl,t-wh),(s,wh))
def heads(b,f,g,c):
    d=a-b
    return [(b,f,f,y*(b*f+d*g+S)+c),(d,g,(1-b)*g-b*f,y*((d-b)*g+S)+c)]
def plane(cuts):
    # Integral of the minorant is p*P+q*W-z*h*F.
    p,q,z=1,0,1
    for (slope,weight),(lo,hi) in zip(terms,cuts):
        lo,hi=F(lo,1000),F(hi,1000)
        p-=weight*slope*(hi-lo)
        q+=weight*(hi-lo)
        z+=weight*(y-slope)*(hi*hi-lo*lo)
    return p,q,z
planes=(plane(((0,1000),(0,1000),(925,1000))),plane(((0,963),(0,735),(0,0))))
def lower(b,f,g,c,planes):
    mass=b*f+(a-b)*g
    val=y*((a-G)*(a-mass)-(mass+S)*r*(1+G+y))+c*((1-r)*y-r-F('.7')*y)
    for (h,w,P,W),(p,q,z) in zip(heads(b,f,g,c),planes):
        val+=y*h*(p*P+q*W-z*h*w)
    return val
def check():
    best=1
    for (f,g),c in product(((0,0),(0,gu),(fu,fu),(fu,gu)),(0,cm)):
        l,m,h=(lower(F(i,10),f,g,c,planes) for i in (3,4,5))
        line=(l,2*m-(l+h)/2,h)
        print(f,g,c,*[x*10**9//1 for x in line])
        best=min(best,*line)
    return best
if __name__=='__main__':
    if check()<=F(14150,10**9):raise ArithmeticError("obstruction")
    row=list(map(F,Path('prior73.txt').read_text().splitlines()[14].split()))
    if not (row[0]==y and 0<row[1]<=fu and row[1]<=row[2]<=gu and row[3]<=k
            and row[3]+row[13]<=t and row[14]<=sl and row[11]<=v and F('.3')<=row[12]<a):
        raise ValueError('row 15 outside class')
