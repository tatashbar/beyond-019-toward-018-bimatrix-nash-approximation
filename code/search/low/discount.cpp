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
double sq(double a){return max(0.,a)*max(0.,a);}
double pole(double a,double b){return a*b<0?sq(max(a,b))/abs(a-b):max(a,0.)+max(b,0.);}
struct row{
 double E1; double r,gamma,y0,y1,chi,fee,bate,V,ref,M1,M2,mult;
 double f,g,k,p0,rho,cov,K,C,B,eps,sl;
 double k2,eps2,sl2,Q2,kmax,q,Q,E0,eta,z,s,ww,wl,del,len,b,A,S,p,gap,d,T=1.38,Rt=.059,Xc=.97;
 row(double *a,double *t){
  r=t[0];gamma=t[1];y0=t[2];y1=t[3];chi=t[4];fee=t[5];bate=t[6];V=t[7];ref=t[8];M1=t[9];M2=t[10];mult=t[11];
  f=a[0];g=a[1];k=a[2];p0=a[3];rho=a[4];cov=a[5];K=a[6];C=a[7];B=a[8];eps=a[9];sl=a[10];
  k2=a[11];eps2=a[12];sl2=a[13];kmax=k+eps;q=r/(1-r);Q=min(q+V,q/(1-V/(k*ref)));Q2=min(q+V,q/(1-V/(k2*ref)));s=Q/k;ww=(Q-kmax*sl)/(s-sl);wl=kmax-ww;
  del=max(0.,.5-B*f-(.5-B)*g);len=.5-gamma;b=.5-B;A=(1-B)*g-B*f;S=.25/gamma-.5;p=p0-len*del;d=r*(1+gamma);
  double lo=0,hi=V;
  for(int i=0;i<34;++i){
   double e=(lo+hi)/2;
   double n=(V-e)*(r*q+e);
   if(n*q/(q+e)+(V-r*q-2*e)*e>0)lo=e;else hi=e;
   E0=(1-r)/r*e*n/(ref*r*(q+e));
  }
  double co=CO,lam=LAM,top=TOP;
  E1=max(0.,E0-co*top);
  lo=0; hi=V;
  for(int i=0;i<34;++i){
   double e=(lo+hi)/2;
   double n=(V-e)*(r*q+e);
   if(n*q/(q+e)+(V-r*q-2*e)*e+q*r*ref*(q+e)*co*lam>0)lo=e;else hi=e;
   E1=max(E1, (1-r)/r*e*n/(ref*r*(q+e)) - co*lam*(V-e));
  }
  eta=V/ref;z=1-kmax-eta;gap=E0/z;
 }
 double common(double o,double e,double W,double rate,double A,double est,double iest,int M,double Q,double sl,double s,double wl){
    double Vt=Q*W*W/rate,w=sl*wl/Q,res=0;
    for(int j=0;j<M;++j){
      double x=j*1./M,y=(j+1)*1./M,c=.5*(x+y);
      double D1=est-s*A-2*W*c*(iest-s),D2=est-sl*A-2*W*c*(iest-sl),den=Vt*c*(1-c);
      double h=w+clamp(mult*D1/den+(1-w)/2,0.,1-w)-clamp(-mult*D2/den+w/2,0.,w);
      double a=o+(e-o)*x,b=o+(e-o)*y;
      double U=.5*Vt*(c*c+(1-2*c)*x),Z=.5*Vt*(c*c+(1-2*c)*y);
      double X=A-2*W*x,Y=A-2*W*y;
      res+=w*(a+b-sl*(X+Y))+(w-h)*(w-h)*(U+Z)
         +w*pole((2*h-w)*U-a+sl*X,(2*h-w)*Z-b+sl*Y)
         +(1-w)*pole(a-s*X+(1+w-2*h)*U,b-s*Y+(1+w-2*h)*Z);
    }
    return Q*W*res/(2*M);
 }
 double sup(double a,double b,double W,double rate,double Q){
    double V=Q*Q*W*W*W/rate,C=Q*W*abs(a-b)/2,J=V/4;
    double value=Q*W*pole(a,b)/2+V/48;
    if(a*b<0 && C>J){
     double t=max(a,b)/abs(a-b);
     value-=J*t*t*(1-t)*(1-t)*max(0.,1-J*(1-2*t)*(1-2*t)/(C-J/2));
    }
    return value;
 }
 double scalar(double u,double w,double y,double w0){
    double x=2*(B*u+b*w);
    auto tri=[&](double U){double a=1+q*x,b=a+(min(x,Xc)-q)*(1/T-q);return (sq(U)-sq(U-2*b*Rt))/(4*b)+sq(U-2*a*Rt)/(4*a);};
    double U=S*y-x/2;
    double v=(len*del+S*(E1-d-r*y))*y+(Xc-q)*pow(Rt/T,2)*max(0.,x-T)+tri(U)-p*(x-y)-(rho-cov*(w-y))*(u-w);
    if(y1>.45)v+=.023/.065*(tri(U+.013*.065/.023)-tri(U));
    v+=u*C*max(0.,f*B*u+g*b*w+S*y+chi-K)+fee+chi*((1-r)*(y-q)+.0005-x/2-bate*y);
    double y0m=(y0+y1)/2;
    for(int j=0;j<2;++j){
      double k=j?k2:this->k,sl=j?sl2:this->sl,kmax=j?k+eps2:this->kmax,Q=j?Q2:this->Q,s=Q/k,ww=(Q-kmax*sl)/(s-sl),wl=kmax-ww,z=1-kmax-eta,gap=E0/z;
      double F=j?g:f,X=j?A:f,W=j?b:B,rate=j?r+cov/(b*g):r-C-EPS,mu=j?w:u;
      double o=j?b*w-B*u+(S*y+chi)/g:(f*B*u+g*b*w+S*y+chi)/f,e=o-2*W*mu;
      if(!j){
        double H=min(1.,2*W/HC),mass=W-HC*(2*H-H*H)/4, var=W-HC*(H-H*H*H/3)/2-mass*mass/W;
        double inc=f*(mass*u-H*max(0.,B*u-(o-ON)/2)-TOP*var/(4*EPS));
        v+=TOP*max(0.,S*CO*y-inc);
      }
      v+=mu*((sq(X)-sq(X-2*W*F))/(4*F)-F*(d+r*mu)*W)
       +F/4*(eta*(sq(o)-sq(e))+z*(sq(o-gap)-sq(e-gap)+4*W*gap*mu));
      double as=o-s*X/F,bs=e-s*(X-2*W*F)/F,al=o-sl*X/F,bl=e-sl*(X-2*W*F)/F;
      v+=F/4*(ww*(sq(as)-sq(bs))+wl*(sq(al)-sq(bl)));
      if(!j&&M1>0) v+=F*common(o,e,W,rate,X/F,(B+g*b/f)*w0+(S*y0m+chi)/f,w0,M1,Q,sl,s,wl);
      else if(j&&M2>0) v+=F*common(o,e,W,rate,X/F,(b-B)*y0m+(S*y0m+chi)/g,y0m,M2,Q,sl,s,wl);
      else v+=F/Q*(s*ww*sup(as,bs,W,rate,Q)+sl*wl*sup(al,bl,W,rate,Q));
    }
    return v;
 }
};
extern "C" void vec(double *a,double *t,int n,double *pt,double *res){
 row R(a,t);for(int i=0;i<n;++i) res[i]=R.scalar(pt[4*i],pt[4*i+1],pt[4*i+2],pt[4*i+3]);
}
extern "C" void price(double *a,double *t,int n,double *prc,double *res){
 row R(a,t);double r=R.r,q=R.q,k=max(R.kmax,R.k2+R.eps2),s=R.s,sl=R.sl,Q=R.Q,jl=k*sl,K=R.K,C=R.C,len=R.len,d=1-r;
 double cap=r*sq(R.y0-.45)/R.y0,H=cap*.065/.023;
 grid phi(q,len,1);
 for(int j=0;j<256;j++){
   phi.pts[j]=max(0.,phi.pts[j]-R.chi);
   phi.cum[j+1]=phi.cum[j]+phi.pts[j];
 }
 for(int j=0;j<n;++j){
  double z=prc[j],al=r*(1+1/z),be=r*(1+z),t2=1/z+1/(z*z),T=1-al,Tp=max(0.,T-q/z),lim=min({sl,R.sl2,min(s,R.Q2/R.k2)/max(t2,al/q)});
  auto bill=[&](double lm,double t){
   double b=1-t;
   auto hd=[&](double f,double lo,double hi,double s,double sl,double jl,double Q){
   double Z=max({0.,t*al-sl*q,z*r*sq(t*t2-sl)/(4*sl)});
   pr w[12]={{-b,0},{0,-lm}};
   for(int l=0;l<2;++l){
    double sig=l?sl:s,J=l?jl:Q,v=J+t*(1-q*sig);
    w[2+l*5]={v-1,0};w[3+l*5]={v-1+Tp*b,-Tp*lm};w[4+l*5]={J+t*(1-q)-1+T*b,-T*lm};
    w[5+l*5]={J-1+t*(1-q)+b*(d-r*sig),-d*lm};
    w[6+l*5]={J+(l?Z:0)-t*al-b*be*sig,-lm};
   }
   return integrate<12>(w,lo,hi)/(4*f);
   };
   double cost=(T-R.gamma*r)*lm+hd(R.f,(1-2*R.B)*R.f,R.f,s,sl,R.kmax*sl,Q)+hd(R.g,R.A-2*R.b*R.g,R.A,R.Q2/R.k2,R.sl2,(R.k2+R.eps2)*R.sl2,R.Q2);
   double mass=b*R.del,slope=b*T*z,top=T*max(0.,lm-mass),fixed=min(cap,slope*H);
   return cost-len*(min(mass,lm)+phi.mn(slope,top,fixed));
  };
  auto obj=[&](double lm){
   double x=lm/(K*z);
   return max({bill(lm,min(x,lim)),bill(lm,min(x*50/67,lim))-C*K*17/67,bill(lm,0)-C*K*42/25});
  };
  double lo=0,hi=1.5;
  const double G=.6180339887498948482;
  double x=hi*(1-G),y=hi*G,fx=obj(x),fy=obj(y);
  for(int i=0;i<31;i++){
    if(fx<fy){hi=y;y=x;fy=fx;x=hi-G*(hi-lo);fx=obj(x);}
    else{lo=x;x=y;fx=fy;y=lo+G*(hi-lo);fy=obj(y);}
  }
  res[j]=min({fx,fy,obj(0),obj(K*z*lim)});
 }
}
