// Floating proposal only. Validate every final band with the rational verifier.
#include <algorithm>
#include <cmath>
using namespace std;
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
extern "C" double dual(double r,double ga,double f,double g,double k1,double Q1,double K,double fee,double B,double H,double D,double enabled,int N,double rho,double share,double extra,double k2,double Q2,double Vmax){
 double q=r/(1-r),L=1/q,s1=Q1/k1,s2=Q2/k2,s=s1,k=max(k1,k2),d=1-r,e=.5-B*f-(.5-B)*g,del=max(0.,e),a=max(0.,-e),len=.5-ga,A=(1-B)*g-B*f,worst=-1;
 grid phi(q,len,1.);
 double M=share*K, Mmax=max(M,L*((.5-B)*g+(.25/ga-.5)*enabled/L)), minP=(1-2*B)*f;
 for(int j=0;j<=N;j++){
  double z=q+(k/r-1-q)*j/N,al=r*(1+1/z),be=r*(1+z),p=max(0.,1-al),cap=min(1.,s/max(1/(z*z)+1/z,al/q));
  auto head=[&](double lm,double t,double F,double X,double b0,double Q,double sig,double h){
    double m=1-t,c=1-q*sig,v=Q+t*c;
    pr w[12]={{-m,-h},{0,-lm-h},{v-1,-c*h},{v-1+p*m,-p*lm-c*h},{Q-1+t*(1-q)+m*(d-r*sig),-d*lm-(1-q)*h},{Q-t*al-m*be*sig,-lm-p*h},
    {-1,0},{-t,-lm},{Q-1,0},{Q-1+p*m,-p*lm},{Q-1+m*(d-r*sig),-d*lm},{Q-1+m*(1-be*sig),-lm}};
    double lo=max(0.,X-2*F*b0);
    return (h>0?integrate<12>(w,lo,X):integrate<6>(w,lo,X))/(4*F);
  };
  auto eval=[&](double lm,double t1,double t2){
    double dt=t1-t2,h=dt*B*f,lm1=lm+dt*z*M,lm2=lm-h;
    double m=1-t2,u=lm2-m*del;
    double val=(p-r*ga)*lm+B*dt*z*M*p-len*min(lm2,m*del);
    if(u>0&&m>0&&p>0) val-=len*phi.gain(m*z,p,u,min(h,m*a),L*Vmax/m,D,H);
    return val+head(lm1,t1,f,f,B,Q1,s1,0.)+head(lm2,t2,g,A,.5-B,Q2,s2,h);
  };
  auto branch=[&](double ratio){
   double net=K-ratio*M,base=net*z,allow=net*fee;
   if(ratio<0||ratio>1||net<=0)return 1.;
   auto obj=[&](double lm){
    double t1=min(cap,lm/base);
    if(ratio>0&&ratio<1)t1=min(t1,.135/(1-ratio));if(ratio>0) t1=min({t1,lm/(ratio*B*f),extra/(ratio*B*be),max(0.,(minP-lm)/(minP+ratio*z*Mmax))});
    double bill=eval(lm,t1,t1*(1-ratio)),alt=eval(lm,0.,0.)-allow;
    return alt<=0?bill:min(max({bill,alt-allow,eval(lm,.8*t1,.8*t1*(1-ratio))-.2*allow}),bill+alt*alt/(4*allow));
   };
   double lo=0,hi=3;
   const double G=.6180339887498948482;
   double x=hi*(1-G),y=hi*G,fx=obj(x),fy=obj(y);
   for(int i=0;i<24;i++){
    if(fx<fy){hi=y;y=x;fy=fx;x=hi-G*(hi-lo);fx=obj(x);}
    else{lo=x;x=y;fx=fy;y=lo+G*(hi-lo);fy=obj(y);}
   }
   return min({fx,fy,obj(0),obj(min(3.,base*cap))});
  };
  double val=branch(0.);
  if(rho>0&&val>max(-.0005,worst)){
    for(double d:{-.25,-.11,0.,.05,-.05,.1,-.1,.2,-.2}){
      if((d==-.25||d==-.11)&&share!=.425)continue;
      val=min(val,branch(rho+d));
      if(val<=max(-.0005,worst))break;
    }
  }
  worst=max(worst,val);
 }
 return worst;
}
