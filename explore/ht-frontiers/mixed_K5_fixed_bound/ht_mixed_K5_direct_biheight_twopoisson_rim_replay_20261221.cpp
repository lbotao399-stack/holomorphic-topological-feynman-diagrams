#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>
using u64=uint64_t;using i64=int64_t;
constexpr double eps=0x1p-49,tiny=0x1p-1022;
double D(double x){return x-std::abs(x)*eps-tiny;} double U(double x){return x+std::abs(x)*eps+tiny;}
struct I{double l,h;};
I num(double a){return {a,a};}
I operator+(I a,I b){return {D(a.l+b.l),U(a.h+b.h)};}
I operator-(I a,I b){return {D(a.l-b.h),U(a.h-b.l)};}
I operator*(I a,I b){double t[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return {D(*std::min_element(t,t+4)),U(*std::max_element(t,t+4))};}
I inv(I a){if(a.l<=0)throw std::runtime_error("nonpositive inverse");return {D(1/a.h),U(1/a.l)};}
I operator/(I a,I b){return a*inv(b);}
I sq(I a){return a.l<=0&&a.h>=0 ? I{0,U(std::max(a.l*a.l,a.h*a.h))}:I{D(std::min(a.l*a.l,a.h*a.h)),U(std::max(a.l*a.l,a.h*a.h))};}
I rt(I a){if(a.h<0)throw std::runtime_error("negative sqrt");return {a.l<=0?0:D(std::sqrt(a.l)),U(std::sqrt(a.h))};}


struct Bin{I a,b,m;};
int main(){
 const I one=num(1),two=num(2),half=num(.5),pi={3.141592653589793,3.141592653589794},c=num(63)/num(64);
 constexpr int N=352,K=1024,Q=512;
 I z=one;for(int j=0;j<N;j++)z=z*c;
 const I E=two*z/(one+sq(z));
 I C=one,S=num(0),cw=num(0);
 for(int j=1;j<Q;j*=2)cw=rt((one+cw)*half);
 const I sw=rt(one-sq(cw));
 std::vector<I> cc(Q),ss(Q);
 for(int j=0;j<Q;j++){
   cc[j]=sq(C); ss[j]=sq(S);const I old=C;C=C*cw-S*sw;S=S*cw+old*sw;
 }
 const I s3=rt(num(3)), far=(one+s3+pi*half)/(two*pi);
 auto marginal=[&](I lo,I hi){
    I R=num(hi.h),L=num(0),R2=sq(R);
    for(int j=0;j<Q;j++)L=L+rt(rt(rt(cc[j]+R2*ss[j])))/num(Q);
   I old=half*L+half*rt(rt(two*R/s3))+far*R;
   I Rc={std::max(0.,lo.l),std::min(1.,hi.h)},ka=Rc/(one+rt(one-sq(Rc)));
   I L5=num(0), back=one-sq(num(Rc.l));
   for(int j=0;j<Q;j++){
      double tlo=(ka*rt(ss[j])/rt(cc[j])).l;
      double thi=j==Q-1 ? INFINITY : (ka*rt(ss[j+1])/rt(cc[j+1])).h;
      double sup=1.;
      if(tlo>=1.)sup=std::min(1.,(two*num(tlo)/(one+sq(num(tlo)))).h);
      else if(thi<=1.)sup=std::min(1.,(two*num(thi)/(one+sq(num(thi)))).h);
      I Dlo=one-back*sq(num(sup));
      double pen=1.;
      if(Dlo.l>0)pen=std::min(1.,rt(rt(num(Rc.h)/rt(num(Dlo.l)))).h);
      L5=L5+num(pen)/num(Q);
   }
   I att=half*(L+L5);
   return num(std::min({1.,old.h,att.h}))/(one+sq(num(lo.l)));
 };
 std::vector<I> p(K+1);p[K]=E;
 for(int j=K-1;j>=0;j--)p[j]=p[j+1]*c;
 std::vector<Bin> v;
 for(int j=0;j<K;j++)v.push_back({p[j],p[j+1],marginal(p[j],p[j+1])});
 I lo=E;
 for(int j=0;j<4096;j++){
   I hi=lo/c;
   if(hi.h>=1.){v.push_back({lo,one,marginal(lo,one)});break;}
   v.push_back({lo,hi,marginal(lo,hi)});
   lo=hi;
 }
 if(v.back().b.h!=1.)throw std::runtime_error("missing large height endpoint");
 I cells=num(0),diag=num(0);
 for(int i=0;i<K;i++){
   auto x=v[i];I dx=x.b-x.a;
   diag=diag+sq(dx)*sq(x.m); // 2 times triangular area, ratio kernel <=1.
   for(size_t j=i+1;j<v.size();j++){
     auto y=v[j]; I dy=y.b-y.a;
     double w=std::min(1.,(num(x.b.h)/num(y.a.l)).h);
     const I vv=num(w);
     const I jup=pi/(two*(one+rt(one-sq(vv))));
     const double weight=std::min(1.,(vv*jup).h);
     cells=cells+two*dx*dy*x.m*y.m*num(weight);
   }
 }
 I tinyTail=sq(p[0])*(half+num(N+K)/num(63));
 // Archived fully rounded old bound: F * E^2 * (1+N/63).
 const I Fold=num(.012084525104413)/(sq(E)*(one+num(N)/num(63)));
 const I rim=Fold*(cells+diag+tinyTail);
 printf("height eps<=%.15g bins=%zu tiny<=%.15g offDiag<=%.15g diag<=%.15g F<=%.15g rim<=%.15g\n",
 E.h,v.size(),tinyTail.h,cells.h,diag.h,Fold.h,rim.h);
}
