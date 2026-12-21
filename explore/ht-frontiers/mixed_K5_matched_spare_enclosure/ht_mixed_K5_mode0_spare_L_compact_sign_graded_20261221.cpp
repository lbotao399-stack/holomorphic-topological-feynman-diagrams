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
I one=q(1),pi={3.141592653589793,3.141592653589794};
I angle(I u){return u/rt(one-sq(u));}
I positive(I b,I z,I w){
 I d=sq(b*z-w);
 I V=one+sq(b)+d;
 I root=rt((sq(one-b)+d)*(sq(one+b)+d));
 I E=q(2)*b/(V+root);
 E.l=std::max(0.,E.l);E.h=std::min(1.,E.h);
 I m=sq(q(E.l)), jj=one-m/q(8)-sq(m)/q(64);
 I T=b*(one+sq(z))*E;T.l=std::max(0.,T.l);
 return T+q(jj.h)*rt(T);
}
int main(int argc,char**argv) {
 int N=argc>1?std::atoi(argv[1]):64,K=argc>2?std::atoi(argv[2]):8,L=argc>3?std::atoi(argv[3]):8;
 if(N<4||N>128||(N&(N-1))||K<3||K>14||L<3||L>14)throw std::runtime_error("budget");
 double Z=1-std::ldexp(1.,-K),W=1-std::ldexp(1.,-L);
 std::vector<I> z(N),w(N),wm(N),b(N),bm(N),zm(N);
 for(int i=0;i<N;i++){
  double i0=(double)i/N,i1=(double)(i+1)/N;
  double s0=i0*(2-i0),s1=i1*(2-i1);
  double a=Z*s0,c=Z*s1; z[i]={angle(q(a)).l,angle(q(c)).h}; zm[i]=q(c-a);
  a=W*s0;c=W*s1; w[i]={angle(q(a)).l,angle(q(c)).h};
  wm[i]=q(2)/pi*q(c-a)*rt(one-sq(q(a)));
  a=2.*i/N;c=2.*(i+1)/N;b[i]={a,c}; bm[i]=(sq(q(c))-sq(q(a)))/q(2);
 }
 I POS=q(0);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){
   I wmz=bm[i]*wm[k]*q(2)*zm[j];
   I val=positive(b[i],z[j],w[k])+positive(b[i],z[j],q(0)-w[k]);
   // Every value and mass is nonnegative. Only upper endpoints are retained.
   POS=POS+q((wmz*val).h);
 }
 // z omitted both signs: ≤12 per unit W(z) mass, integrated b db gives ≤48(1-Z).
 // w omitted both signs: the full z total ≤4 at each w; use the decreasing omega density.
 I ztail=q(48)*(one-q(Z));
 I wtail=q(16)/pi*(one-q(W))*rt(one-sq(q(W)))*q(2);
 // Signed constant: ∫_0² 4 b db = 8; exact renormalization on [1,2].
 I small=POS+ztail+wtail-q(8)+q(16)/q(15)*q(.694000000000001);
 printf("N=%d Z=%g W=%g; compact positive upper %.17g; ztail %.17g wtail %.17g; compact finite L upper %.17g\n",
 N,Z,W,POS.h,ztail.h,wtail.h,small.h);
}
