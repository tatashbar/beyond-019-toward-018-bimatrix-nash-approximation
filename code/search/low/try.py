from run import *
import sys,os
r=float(os.getenv("R",'.18630'));sav=float(os.getenv("SAV",'18'))*1e-6;M=int(os.getenv("M",8));N=int(os.getenv("N",0))
records={int(t[0]):np.array(t,dtype=float) for t in map(str.split,open(os.getenv('SEED','low2.out')))}
for i in map(int,sys.argv[1:]):
 x=records[i];a=x[13:-2].copy();t=x[1:13].copy()
 t[0]=r;t[9]=M;t[10]=N;t[7]=float(os.getenv('V',t[7]));t[8]=float(os.getenv("REF",t[8]));t[11]=float(os.getenv("MULT",1));a[3]=float(os.getenv('P',a[3]))
 pts,m0=maxima(a,t,grids(t))
 if os.getenv('VER'):print('pts',i,m0,np.round(pts[:6],4))
 mx,av=optimize(a,t,sav=sav,pr=float(os.getenv('PR',0)),show='VER' in os.environ,iterations=int(os.getenv('ITER',9)))
 print('%2d  %4.1f -> %+5.1f %+5.1f P=%7.6f'%(i,m0*1e6,mx*1e6,prices(av,t)[1]*1e6,av[3]),flush=True,file=sys.stderr)
 print(i,*t,*av,mx,prices(av,t)[1],flush=True)
