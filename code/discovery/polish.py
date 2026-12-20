"""Exact changes to the trial parameters at row 13, after numerical fitting."""
from calc import *
trial=Path('testU.18825.2617.txt').read_text().splitlines()
u,f,g,k,p,rho,mu,om,Q,K,fee,V,B=map(F,trial[12].split())
B0=B
B+=F('.008')
f0=f
f+=F('.0025')
g=(B0*f0+(F('.5')-B0)*g-B*f)/(F('.5')-B)
rho=F('.04268459')
mu+=F('.002')
k=F(round(findk(12,float(f),float(g),float(B),eps=.000003)[0]*10**8),10**8)
Q=min(Q0+V,Q0/(1-V/(k*sg)))
trial[12]=' '.join(map(str,[u,f,g,k,p,rho,mu,om,Q,K,fee,V,B]))
Path('final.txt').write_text('\n'.join(trial)+'\n')
print('final row 13',trial[12],flush=True)
