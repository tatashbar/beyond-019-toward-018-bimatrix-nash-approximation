#include <algorithm>
#include <cmath>
using namespace std;
using pr=pair<double,double>;
extern "C" double bill(double r,double ga,double f,double g,double k,double Q,double K,double fee,double B,double H,double D,double enabled,int N){
 double q=r/(1-r),L=1/q,s=Q/k,d=1-r,del=max(0.,.5-B*f-(.5-B)*g),len=.5-ga,A=(1-B)*g-B*f,dw=len/64,chi[64],cum[129]={0},worst=-1;
 for(int i=0;i<64;i++){double t=i*dw/(1-2*i*dw);chi[i]=enabled*(4*q*t*t+2*(L-q)*(t*t-pow(max(t-.026,0.),2)));cum[i+1]=cum[i]+chi[i];}
 for(int j=0;j<=N;j++){
  double z=q+(k/r-1-q)*j/N,al=r*(1+1/z),be=r*(1+z),p=1-al,cap=min(1.,s/max(1/(z*z)+1/z,al/q));
  auto eval=[&](double lm,double t){
    double m=1-t,v=Q+t*(1-q*min(1.,s)),u=lm-m*del;
    double val=(p-r*ga)*lm-len*min(lm,m*del);
    if(u>0&&m>0&&p>0){double add=min(D/p,H*m*z);int id=lower_bound(chi,chi+64,(u-add)/(m*z))-chi;val-=p*dw*(cum[id]*m*z+id*add+(64-id)*u);}
    pr w[6]={{-m,0},{0,-lm},{v-1,0},{v-1+p*m,-p*lm},{Q-1+t*(1-q)+m*(d-r*s),-d*lm},{Q-t*al-m*be*s,-lm}};
    sort(w,w+6);double st[6];int n=0;
    for(int i=0;i<6;i++){
     auto [a,b]=w[i];double x=0;
     while(n>0){auto [c,e]=w[n-1]; if(c<a && (a-c)*st[n-1]<e-b){x=(e-b)/(a-c);break;}n--;}
     st[n]=x;w[n++]={a,b};
    }
    for(int i=0;i<n;i++){
      auto [a,b]=w[i];double l=st[i],h=i+1<n?st[i+1]:100;
      auto ar=[&](double F,double X,double b0){double l0=max(l,X-2*F*b0),h0=min(h,X);return h0>l0?(h0-l0)*(a*(h0+l0)+2*b)/(4*F):0.;};
      val+=ar(f,f,B)+ar(g,A,.5-B);
    }
    return val;
  };
  auto obj=[&](double lm){return max(eval(lm,min(cap,lm/(K*z))),eval(lm,0.)-K*fee);};
  double lo=0,hi=3;
  for(int i=0;i<32;i++){double a=(lo*2+hi)/3,b=(lo+hi*2)/3;if(obj(a)<obj(b))hi=b;else lo=a;}
  worst=max(worst,min({obj(0),obj((lo+hi)/2),obj(min(3.,K*z*cap))}));
 }
 return worst;
}
