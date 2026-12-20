// Floating proposal only. Validate every final band with the rational verifier.
#include <algorithm>
#include <cmath>
using namespace std;
#ifndef EXTRA
#define EXTRA 0
#endif
#ifndef ZETA
#define ZETA 0.
#endif
using pr=pair<double,double>;
namespace {
struct grid {
 double pts[256],cum[257];
 grid(double q,double len,double enabled){
   double L=1/q;
   cum[0]=0.;
   for(int i=0;i<256;i++){
     double u=i*len/256,t=u/(1-2*u),v=max(t-.02525,0.);
     double a=max(0.,q*q/2-t-t*t),y=max(0.,a-t);
     double sharp=q*(4*t+4*t*t-2*(1+q*q)*t/(1+2*t))-2*(L-q)*(a*a-y*y);
     pts[i]=enabled*max(sharp,4*q*t*t+2*(L-q)*(t*t-v*v));
     cum[i+1]=cum[i]+pts[i];
   }
 }
 double mn(double slope,double top,double intercept) const {
   if(top<=intercept)return top;
   if(top>=intercept+slope*pts[255])return intercept+slope*cum[256]/256;
   double x=(top-intercept)/slope;
   int i=lower_bound(pts,pts+256,x)-pts;
   return (slope*cum[i]+i*intercept+(256-i)*top)/256;
 }
 // min(Ts+e0, tλ+(T−t)s+e1, Tλ+(T−t)ν), s=mzφ
 double gain(double mz,double T,double lm,double nu,double t,double D,double H) const {
   double Y=mz*T,e0=min(D,H*Y),top=T*lm;
   if(nu<=0||t>=T)return mn(Y,top,e0);
   double x=mz*(T-t),e1=min(D,H*x);
   top+=(T-t)*nu;
   if((lm*t+e1-e0)*T>=(top-e0)*t)return mn(Y,top,e0);
   return mn(mz*t,t*lm,e0-e1)+mn(x,(T-t)*(lm+nu),e1);
 }
};
template<int n> inline double integrate(pr* w,double lo,double hi){
 if(hi<=lo)return 0;
 double a=w[0].first,b=w[0].second,v=lo*a+b;
 for(int i=1;i<n;++i){
   double c=w[i].first,e=w[i].second,u=lo*c+e;
   if(u>v||(u==v&&c>a)){v=u;a=c;b=e;}
 }
 double val=0.;
 for(;;){
   double C=a,E=b,r=hi;
   for(int i=0;i<n;++i){
     double c=w[i].first,e=w[i].second;
     if(c>a && (c-a)*r>b-e){
       r=(b-e)/(c-a);
       C=c;E=e;
     }
   }
   r=max(r,lo);
   val+=(r-lo)*(a*(lo+r)+2*b);
   if(r>=hi||C<=a)return val;
   a=C;b=E;lo=r;
 }
}
}

extern "C" double dual(double r,double ga,double f,double g,double k1,double Q1,double K,double fee,double B,double H,double D,double upper,int N,double rho,double share,double extra,double k2,double Q2,double lower){
 double q=r/(1-r), L=1/q, s1=Q1/k1,s2=Q2/k2,d=1-r,e=.5-B*f-(.5-B)*g,del=max(0.,e),a=max(0.,-e),len=.5-ga,A=(1-B)*g-B*f,worst=-1;
 grid phi(q,len,1.);
 double S=.25/ga-.5, M=share*K,Mmax=max(M,L*(.5-B)*g+upper*S),minP=(1-2*B)*f,FT=B*f+(.5-B)*g;
 double sw=S*lower,bw=S*upper;
 double mass[8];for(int i=0;i<8;i++)mass[i]=.044/pow(1-(i+1)*len/4,2);
 for(int j=N;j>=0;j--){
  double z=q+(k1/r-1-q)*j/N,al=r*(1+1/z),be=r*(1+z),p=max(0.,1-al),cap=min(1.,s1/max(1/(z*z)+1/z,al/q));
  auto head=[&](double lm,double t,double F,double X,double b0,double Q,double sig,double h){
    double m=1-t,c=1-q*sig,v=Q+t*c;
    pr w[12]={{-m,-h},{0,-lm-h},{v-1,-c*h},{v-1+p*m,-p*lm-c*h},{Q-1+t*(1-q)+m*(d-r*sig),-d*lm-(1-q)*h},{Q-t*al-m*be*sig,-lm-p*h},
    {-1,0},{-t,-lm},{Q-1,0},{Q-1+p*m,-p*lm},{Q-1+m*(d-r*sig),-d*lm},{Q-1+m*(1-be*sig),-lm}};
    double lo=max(0.,X-2*F*b0);
    return (h>0?integrate<12>(w,lo,X):integrate<6>(w,lo,X))/(4*F);
  };
  auto eval=[&](double lm,double t1,double t2,double t3){
    double dt=t1-t2,dx=t2-t3,h=dt*B*f,ht=h+dx*FT,lm1=lm+z*(dt*M+dx*sw),lm2=lm-h+z*dx*sw,lt=lm-ht;
    double m=1-t3,u=max(0.,lt-m*del);
    double val=(p-r*ga)*lm+(B*dt*M+dx*(B*sw+(.5-B)*bw))*z*p-len*min(lt,m*del);
    double slope=m*p*z,fixed=min(D,slope*H),step=min(ht,a*m);
    if(step>0){
     auto clip=[&](double coef,double top,double inc,int i){
      int l=i*32,r=l+32;
      if(top<=inc||coef<=0)return min(top,inc);
      if(top>=inc+coef*phi.pts[r-1])return inc+coef*(phi.cum[r]-phi.cum[l])/32;
      if(top<=inc+coef*phi.pts[l])return top;
      int k=lower_bound(phi.pts+l,phi.pts+r,(top-inc)/coef)-phi.pts;
      return ((k-l)*inc+coef*(phi.cum[k]-phi.cum[l])+(r-k)*top)/32;
     };
     double t=min(.211,p),y=m*(p-t)*z,d=min(D,H*y);
     for(int i=0;i<8;i++){
      double aa=u+min(ht,m*max(0.,a-mass[i])),bb=u+step;
      double top=t*aa+(p-t)*bb;
      if(aa==bb||t==p||(t*aa+d-fixed)*p>=(top-fixed)*t) val-=len/8*clip(slope,top,fixed,i);
      else val-=len/8*(clip(slope-y,t*aa,fixed-d,i)+clip(y,(p-t)*bb,d,i));
     }
    }else val-=len*phi.mn(slope,p*u,fixed);
    return val+head(lm1,t1,f,f,B,Q1,s1,0.)+head(lm2,t2,g,A,.5-B,Q2,s2,h);
  };
  auto branch=[&](double ratio,double drift){
   double net=K-ratio*M-drift*sw,base=net*z,allow=net*fee;
   if(ratio<0||ratio+drift>1.0000000001||net<=0)return 1.;
   double limit=cap;
   if(ratio>0&&ratio<1)limit=min(limit,.135/(1-ratio));
   if(ratio>0)limit=min(limit,extra/(ratio*B*be));
   auto obj=[&](double lm){
    double t=min(limit,lm/base);
    if(ratio+drift>0)t=min(t,min(lm/(ratio*B*f+drift*FT),max(0.,minP-lm)/(minP+z*(ratio*Mmax+drift*bw))));
    double t2=t*(1-ratio),t3=t*(1-ratio-drift),bill=eval(lm,t,t2,t3),ex=eval(lm,0.,0.,0.)-allow;
    if(ex>0)bill=min(bill+ex*ex/(4*allow),max({bill,ex-allow,eval(lm,.8*t,.8*t2,.8*t3)-.2*allow}));
    return bill;
   };
   double lo=0,hi=min(3.,max(.20,2*base*limit));
   const double G=.6180339887498948482;
   double x=hi*(1-G),y=hi*G,fx=obj(x),fy=obj(y);
   for(int i=0;i<24;i++){
    if(fx<fy){hi=y;y=x;fy=fx;x=hi-G*(hi-lo);fx=obj(x);}
    else{lo=x;x=y;fx=fy;y=lo+G*(hi-lo);fy=obj(y);}
   }
   return min({fx,fy,obj(0),obj(min(3.,base*limit))});
  };
  double val=branch(0.,0.);
  if(rho>0&&val>max(-.0003,worst)){
   for(double ra:{rho,rho+.05,rho-.05,rho+.10,rho-.1,rho+.2,rho-.2,.45,.35,.5,.25,.55}){
     if(ra<=0||ra>1)continue;
     if(a>1e-9&&(ra==rho||ra==.45||ra==.35||ra==.5||ra==.25||ra==.55)){
      for(double dr:{1-ra,.4,.2,.1}){
       val=min(val,branch(ra,dr));if(val<=max(-.0003,worst))break;
      }
     }
     if(val<=max(-.0003,worst))break;
     if(ra==rho||abs(ra-rho)<.201)val=min(val,branch(ra,0.));
     if(val<=max(-.0003,worst))break;
   }
  }
  worst=max(worst,val);
 }
 return worst;
}

