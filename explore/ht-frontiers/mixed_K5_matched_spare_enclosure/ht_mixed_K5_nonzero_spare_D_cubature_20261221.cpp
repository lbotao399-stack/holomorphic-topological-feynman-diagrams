#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>
constexpr double eps=0x1p-49,tiny=0x1p-1022;
double dn(double x){return x-std::abs(x)*eps-tiny;}
double up(double x){return x+std::abs(x)*eps+tiny;}
struct I{double l,h;};
I q(double x){return{x,x};}
I operator+(I a,I b){return{dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return{dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){double e[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return{dn(*std::min_element(e,e+4)),up(*std::max_element(e,e+4))};}
I sq(I a){double x=a.l*a.l,y=a.h*a.h;return{a.l<=0&&a.h>=0?0:dn(std::min(x,y)),up(std::max(x,y))};}
I rt(I a){if(a.h<0)throw std::runtime_error("negative");return{a.l<=0?0:dn(std::sqrt(a.l)),up(std::sqrt(a.h))};}
I inv(I a){if(a.l<=0)throw std::runtime_error("inverse");return{dn(1/a.h),up(1/a.l)};}
I operator/(I a,I b){return a*inv(b);}
I one=q(1);
I primitive(I t){return t*(one-sq(t)/q(3));}
I G(I a,I d){
 I b=sq(d), am=sq(one-a)+b,ap=sq(one+a)+b;
 I denominator=one+sq(a)+b+rt(am*ap);
 I val=q(4)*inv(sq(denominator));
 return{std::max(0.,val.l),std::min(1.,val.h)};
}
int main(int argc,char**argv){
 int N=argc>1?std::atoi(argv[1]):64, K=argc>2?std::atoi(argv[2]):6;
 if(N<4||N>192||(N&(N-1))||K<2||K>12)throw std::runtime_error("grids");
 double T=1-std::ldexp(1.,-K);
 std::vector<I> z(N), mt(N), aa(N), ma(N);
 for(int i=0;i<N;i++){
  double lo=T*i/N,hi=T*(i+1)/N;
  z[i]={ (q(lo)/rt(one-sq(q(lo)))).l,(q(hi)/rt(one-sq(q(hi)))).h};
  mt[i]=primitive(q(hi))-primitive(q(lo));
  double al=(double)i/N,ah=(double)(i+1)/N;
  aa[i]={al,ah}; ma[i]=(sq(q(ah))-sq(q(al)))/q(2);
  if(mt[i].l<=0||ma[i].l<=0)throw std::runtime_error("negative mass");
 }
 I total=q(0);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  I az=aa[i]*z[j];
  I mj=ma[i]*mt[j]*q(2);
  for(int k=0;k<N;k++){
   I kG=G(aa[i],az-z[k])+G(aa[i],az+z[k]);
   total=total+mj*mt[k]*kG;
  }
 }
 I mtail=q(2)*(primitive(one)-primitive(q(T)));
 I tail=q(4)/q(3)*mtail;
 I res=total+I{0,tail.h};
 I D=res/(q(48)*rt(I{3.141592653589793,3.141592653589794}));
 printf("grid %d %d; retained K [%.17g,%.17g]; tail %.17g; global D [%.17g,%.17g]\n",N,K,total.l,total.h,tail.h,D.l,D.h);
}
