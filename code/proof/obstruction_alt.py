"""Reconstruction by segment integrals and polynomial minima in the two time lengths."""
from fractions import Fraction as R
r=R(93,500)
g=R(2617,10000)
h=R(87,200)
half=R(1,2)
S=1/(4*g)-half
K=R(241,500)
T=R(547,1000)
D=R(77,250)
Q=r/(1-r)+R(1,1000)
u=Q/K
w=(Q-T*D)/(u-D)
F=R(91,100);G=R(197,200)
def start(b,f,j,c):
    m=f*b+j*(half-b)
    return (f,h*(m+S)+c,f*b),(j-b*(j+f),h*((half-2*b)*j+S)+c,j*(half-b))
def arg(vec,z,s):
    p,v,m=vec
    return v-2*z*h*m-s*(p-2*z*m)
blocks=([(R(0),R(1),0,1-T),(R(0),R(1),D,T-w),(R(37,40),R(1),u,w)],
        [(R(0),R(963,1000),0,1-T),(R(0),R(147,200),D,T-w)])
def calc(x,f,j,c,slices):
    z=half-x
    val=(half-g)*max(0,half-f*x-j*z)
    val-=(S+f*x+j*z)*(r+r*g+r*h)
    for vec,l,blocks in zip(start(x,f,j,c),(x,z),slices):
        part=vec[0]-vec[2]
        for a,b,s,t in blocks:
            part+=t*(b-a)*(arg(vec,a,s)+arg(vec,b,s))/2
        val+=l*part
    return h*val+c*((1-r)*(h-r/(1-r))-h/2-h/5)
least=1
for f,j in ((0,0),(0,G),(F,G),(F,F)):
    for c in (0,R(1,50)):
        l,m,v=[calc(R(k,10),f,j,c,blocks) for k in (3,4,5)]
        # quadratic A*z*z+B*z+m on [-1,1]
        A=(l+v)/2-m;B=(v-l)/2
        least=min(least,l,v)
        if A>0 and abs(B)<2*A:least=min(least,m-B*B/(4*A))
if not isinstance(least,R) or least<=R(14150,10**9):raise ArithmeticError(least)
print('Independent quadratic minimum in billionths rounded down',least*10**9//1)
