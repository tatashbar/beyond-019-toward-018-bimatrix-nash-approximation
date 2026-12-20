// Independent checker for Gondauri (Zenodo 24614867), equations (3.18)-(3.29).
// g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all enclose.cpp -o enclose
// ./enclose < constants.txt
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
using namespace std;
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
using N=int64_t;
using W=__int128;
constexpr N U=N(1)<<42;
N down(W n,W d=U) {
    assert(d>0);
    W v=n/d-(n%d<0);
    assert(v>INT64_MIN && v<INT64_MAX);
    return N(v);
}
N up(W n,W d=U){return -down(-n,d);}
struct R {
    N a,b;
    R(N t=0):a(t*U),b(t*U){}
    R(N l,N h):a(l),b(h){assert(a<=b);}
    N width()const{return b-a;}
    N mid()const{return a+width()/2;}
    N mag()const{return max(-a,b);}
};
R frac(N n,N d){return R(down(W(n)*U,d),up(W(n)*U,d));}
R operator-(R x){return R(-x.b,-x.a);}
R operator+(R x,R y){return R(x.a+y.a,x.b+y.b);}
R operator-(R x,R y){return x+(-y);}
R operator*(R x,R y){
    auto corners=minmax({W(x.a)*y.a,W(x.a)*y.b,W(x.b)*y.a,W(x.b)*y.b});
    return R(down(corners.first),up(corners.second));
}
R inv(R x){assert(x.a>0);return R(down(W(U)*U,x.b),up(W(U)*U,x.a));}
R hull(R x,R y){return R(min(x.a,y.a),max(x.b,y.b));}
R smaller(R x,R y){return R(min(x.a,y.a),min(x.b,y.b));}
R square(R x){return x.a<=0 && x.b>=0 ? R(0,up(W(x.mag())*x.mag())) : x*x;}
// Integral of a positive-part linear interpolation divided by eight.
// Evaluate at corners by monotonicity, using one division in the mixed case.
R jpoint(N a,N b){
    if(a<b)swap(a,b);
    if(a<=0)return R(0);
    W n=b>=0 ? W(a+b) : W(a)*a, d=b>=0 ? W(16) : W(16)*(a-b);
    return R(down(n,d),up(n,d));
}
R tent(R x,R y){return R(jpoint(x.a,y.a).a,jpoint(x.b,y.b).b);}
// The partial derivative in the first endpoint equals the integral of (1-u)/8
// over {u:(1-u)a+ub>0}. It is monotone in both endpoints.
R jgrad(N a,N b){
    if(a==0 && b==0)return R(0,U/16);
    if(a<=0 && b<=0)return R(0);
    if(a>=0 && b>=0)return frac(1,16);
    R h=square(a<0 ? frac(b,b-a) : frac(-b,a-b));
    return (a<0?h:R(1)-h)*frac(1,16);
}
R slope(R x,R y){return R(jgrad(x.a,y.a).a,jgrad(x.b,y.b).b);}
struct D {
    R val;
    array<R,3> d{};
    D(R r):val(r){}
    D(N k=0):val(k){}
    D(R r,int idx):val(r){d[idx]=R(1);}
};
D operator+(const D &x,const D &y){
    D z(x.val+y.val);
    for(int i=0;i<3;++i)z.d[i]=x.d[i]+y.d[i];
    return z;
}
D operator-(const D &x) {
    D z(-x.val);
    for(int i=0;i<3;++i)z.d[i]=-x.d[i];
    return z;
}
D operator-(const D &x,const D &y){return x+(-y);}
D operator*(const D &x,const D &y){
    D z(x.val*y.val);
    for(int i=0;i<3;++i)z.d[i]=x.val*y.d[i]+x.d[i]*y.val;
    return z;
}
D inv(const D &x){
    D z(inv(x.val));R fac=-square(z.val);
    for(int i=0;i<3;++i)z.d[i]=fac*x.d[i];
    return z;
}
D smaller(const D &x,const D &y){
    if(x.val.b<=y.val.a)return x;
    if(y.val.b<=x.val.a)return y;
    D z(smaller(x.val,y.val));
    for(int i=0;i<3;++i)z.d[i]=hull(x.d[i],y.d[i]);
    return z;
}
D square(const D &x){
    D z(square(x.val));
    for(int i=0;i<3;++i)z.d[i]=R(2)*x.val*x.d[i];
    return z;
}
D tent(const D &x,const D &y){
    D z(tent(x.val,y.val));
    R px=slope(x.val,y.val),py=slope(y.val,x.val);
    for(int i=0;i<3;++i)z.d[i]=px*x.d[i]+py*y.d[i];
    return z;
}
R gate[12],p[28];
const R low=frac(4055,16384),high=frac(264787,65536);
const int knots[]={7,8,9,10,11,12,13,14,16,20,24,32};
const int kh[]={4,6,7,8,9,10,11,12,13,14,16,20,24};
const int ky[]={8,10,12,14,16};
template<class T>T pluspart(T a){return -smaller(-a,T(0));}
template<class T>T cap(T a){return smaller(T(1),pluspart(a));}
template<class T>T formula(int slab,T z,T x,T y) {
    const T lo(low),hi(high),a(frac(20000001,10000000000LL)),b(frac(1,625));
    const T r(frac(124,501)),d=r*4,weight=1-b*5;
    T f=1;
    if(slab>=2){
        int i=slab-2;
        f=T(gate[i])+(T(gate[i+1])-T(gate[i]))*(z*8-knots[i])*T(frac(1,knots[i+1]-knots[i]));
    }
    T h=y+f*x, l=(h-f*2)*T(frac(1,2)),q=(y-f*x)*T(frac(1,2));
    T dx=pluspart(y-x), v=square(dx);
    T tail=v*smaller(hi*inv(8*(hi*2+x+y)-v*inv(hi+x)), T(frac(1,30))+dx*inv(80*y));
    T F=(f*x-y)*T(frac(1,8))+d*tent(l,q)+tail;
    F=F+((1-r)*square(h)+r*square(pluspart(2*l))-square(pluspart(2*q)))*inv(16*f);
    T yz=pluspart(y-z), pz=f*z;
    T corr=f*T(frac(1,8))+(3*(y+pz)+pluspart(y+pz-2*f)+4*pluspart(y-pz))*T(frac(1,32));
    corr=corr-yz*T(frac(1,8))-pz*T(frac(1,5))+f*T(frac(1,128))*cap(8*z-7)*(1+cap(4*(y-z)));
    T P=T(p[0])+z*T(p[1])+y*(T(p[2])+z*T(p[3])+y*T(p[4]))+yz*T(p[5])+pluspart(z-y)*T(p[6]);
    for(int i=0;i<13;++i)P=P+T(p[7+i])*pluspart(z-T(frac(kh[i],8)));
    for(int i=0;i<5;++i)P=P+y*T(p[20+i])*pluspart(z-T(frac(ky[i],8)));
    T Q=T(p[25])+y*(T(p[26])+y*T(p[27]));
    T sigma=slab==0?T(0):slab==1?4*z-3:T(frac(1,2));
    T E=T(frac(5,1536))*square(1-sigma);
    if(slab==0){
        T u=pluspart((x+y-2*lo)*inv(2*(1-lo)));
        E=smaller(E,T(frac(5,384))*square(u)*u);
    } else if(slab>=2){
        T delta=pluspart(1-x)+pluspart(x-1),k=5*d*inv(32*weight);
        T ratio=smaller(T(frac(1,4)),pluspart(-l*q)*inv(-smaller(-square(l-q),-square(f*k))));
        T gain=smaller(T(frac(3,4)),pluspart(12*delta*square(ratio)-k)*inv(-smaller(k-delta,-k*T(frac(1,3)))));
        E=E*f*(1-gain);
    }
    T m=smaller(2*(x-lo)*(hi-x)*inv(3*(hi-lo)),5*d*(1-sigma)*inv(48*weight));
    T V=smaller(square(d)*E*inv(weight),f*m*(T(frac(3,16))*d*(1-sigma)-T(frac(9,10))*weight*m));
    return F+V-(corr+P)*(x-z)-(T(frac(1,8))-y*T(frac(1,80))+Q)*(z-y)
        +a*T(frac(1,2))*(f*x+y)-T(frac(62,625))*(f*square(x)+square(y));
}
N visited=0,passed=0,worst=INT64_MIN,height=0;
void cover(int slab,array<R,3> box,int depth) {
    ++visited;
    height=max(height,N(depth));
    auto [z,x,y]=box;
    int j=0;
    for(int i=1;i<3;++i)if(box[i].width()>box[j].width())j=i;
    if(box[j].width()<=U/2){
        auto h=formula(slab,D(z,0),D(x,1),D(y,2));
        N bound=h.val.b;
        constexpr N target=-(U+999999)/1000000;
        if(bound>target){
            N center=formula(slab,R(z.mid(),z.mid()),R(x.mid(),x.mid()),R(y.mid(),y.mid())).b;
            N part=0;
            for(int i=0;i<3;++i){
                N err=up(W(h.d[i].mag())*(box[i].b-box[i].mid()));
                center+=err;
                if(err>part && box[i].width()>1){part=err;j=i;}
            }
            bound=min(bound,center);
        }
        if(bound<=target){++passed;worst=max(worst,bound);return;}
    }
    if(depth>=95 || box[j].width()<=1){cerr<<"unresolved box\n";exit(1);}
    auto right=box;
    right[j].a=box[j].b=box[j].mid();
    cover(slab,box,depth+1);
    cover(slab,right,depth+1);
}
int main(){
    for(auto &c:gate){N n;assert(cin>>n);c=frac(n,1000000000);}
    for(auto &c:p){N n;assert(cin>>n);c=frac(n,1000000000);}
    N start=low.a;
    for(int i=0;i<13;++i){
        N end=i==0 ? 3*U/4 : i==12 ? high.b : knots[i-1]*(U/8);
        R all(low.a,high.b);
        cover(i,{R(start,end),all,all},0);
        start=end;
        cout<<"Slab "<<i+1<<"  cumulative leaves "<<passed<<endl;
    }
    assert(visited==2*passed-13 && W(worst)*1000000<=-U);
    cout<<"PASS  nodes "<<visited<<"  leaves "<<passed<<"  max depth "<<height
        <<"  upper "<<worst<<"/"<<U<<"\n";
}
