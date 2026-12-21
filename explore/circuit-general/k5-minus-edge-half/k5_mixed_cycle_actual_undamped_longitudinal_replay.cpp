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
constexpr int M=512,N=220,SCALE=100000000;
constexpr unsigned P1=998244353,P2=1004535809;
template<unsigned MOD> unsigned powmod(unsigned a,unsigned n){unsigned z=1;while(n){if(n&1)z=(u64)z*a%MOD;a=(u64)a*a%MOD;n>>=1;}return z;}
template<unsigned MOD> struct NTT{
  std::array<unsigned,M> fwd,rev;
  NTT(){unsigned w=powmod<MOD>(3,(MOD-1)/M),v=powmod<MOD>(w,MOD-2);fwd[0]=rev[0]=1;
    for(int j=1;j<M;j++){fwd[j]=(u64)fwd[j-1]*w%MOD;rev[j]=(u64)rev[j-1]*v%MOD;}}
  void run(std::array<unsigned,M>&x,bool iv){
   for(int i=1,j=0;i<M;i++){int b=M>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j)std::swap(x[i],x[j]);}
   const auto&w=iv?rev:fwd;
   for(int len=2;len<=M;len*=2)for(int i=0;i<M;i+=len)for(int j=0;j<len/2;j++){
    unsigned a=x[i+j],b=(u64)x[i+j+len/2]*w[j*(M/len)]%MOD;
    unsigned s=a+b, t=a+MOD-b;x[i+j]=s>=MOD?s-MOD:s;x[i+j+len/2]=t>=MOD?t-MOD:t;}
   if(iv){const unsigned s=powmod<MOD>(M,MOD-2);for(auto&a:x)a=(u64)a*s%MOD;}
  }
};
using V=std::array<unsigned,M>;
std::array<V,N> X1,Y1,X2,Y2;
int main(){
 const I one=num(1),two=num(2),half=num(.5),pi={3.141592653589793,3.141592653589794},c=num(47)/num(48);
 std::array<I,M+1> ct,st;
 I cw=num(-1);for(int j=1;j<M/2;j*=2)cw=rt((one+cw)*half);
 I sw=rt(one-sq(cw));
 ct[0]=one;st[0]=num(0);
 for(int j=0;j<M;j++){ct[j+1]=ct[j]*cw-st[j]*sw;st[j+1]=st[j]*cw+ct[j]*sw;if((j+1)%(M/4)==0){int k=(j+1)/(M/4);ct[j+1]=num(k==2?-1:(k==4?1:0));st[j+1]=num(k==1?1:(k==3?-1:0));}}
 std::array<I,N+1> p,chor,shor;
 p[0]=one;for(int i=1;i<=N;i++)p[i]=p[i-1]*c;
 for(int i=0;i<=N;i++){I A=inv(p[i]);chor[i]=(A+p[i])*half;shor[i]=(A-p[i])*half;shor[i].l=std::max(0.,shor[i].l);}
 NTT<P1> T1;NTT<P2>T2;
 u64 sxmax=0,symax=0;
 for(int i=0;i<N;i++){
   I z=rt(p[i]*p[i+1]),r=two*z/(one+sq(z)),b=(one-sq(z))/(one+sq(z)),rad=chor[i+1]-chor[i],vol=rad*two*pi/num(M);
   u64 sx=0,sy=0;
   for(int j=0;j<M;j++){
    const double C=std::min(1.,std::max({std::abs(ct[j].l),std::abs(ct[j].h),std::abs(ct[j+1].l),std::abs(ct[j+1].h)}));
    const double S=std::min(1.,std::max(st[j].h,st[j+1].h));
    const I A=one-sq(b*num(C)),B=one-b*num(S);
    const I y0=vol*r*r*r/(num(4)*pi*A*B);
    const I y=y0*rt(rt(r/(two*rt(A)))),x=y;
    unsigned ix=(unsigned)std::ceil((x*num(SCALE)).h),iy=(unsigned)std::ceil((y*num(SCALE)).h);
    sx+=ix;sy+=iy;X1[i][j]=ix%P1;Y1[i][j]=iy%P1;X2[i][j]=ix%P2;Y2[i][j]=iy%P2;
   }
   sxmax=std::max(sxmax,sx);symax=std::max(symax,sy);
   T1.run(X1[i],false);T1.run(Y1[i],false);T2.run(X2[i],false);T2.run(Y2[i],false);
 }
 if((__uint128_t)sxmax*symax>=(u64)P1*P2 || (u64)P1*P2<=(u64)P1)throw std::runtime_error("CRT mass wrap");
 unsigned g=powmod<P2>(P1,P2-2);
 constexpr int JJ=1024,JJQ=128;
 std::array<double,JJ+1> Jtab;
 for(int i=0;i<JJ;i++){
   const I n=num(i)/num(JJ);I z=num(0);
   for(int k=0;k<JJQ;k++){
    const I v=num(k)/num(JJQ),v2=sq(v);
    z=z+rt((one-v2)*(one-sq(n)*v2))/(one-n*v2);
   }
   Jtab[i]=std::min(1.,(z/num(JJQ)).h);
 }
 Jtab[JJ]=1.;
 double total=0.;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  V a,b;
  for(int k=0;k<M;k++){int mk=(M-k)%M;a[k]=(u64)X1[i][k]*Y1[j][mk]%P1;b[k]=(u64)X2[i][k]*Y2[j][mk]%P2;}
  T1.run(a,true);T2.run(b,true);
  const I dh=chor[std::max(0,std::abs(i-j)-1)],rad=shor[i]*shor[j];
  double sum=0.;
  for(int k=0;k<M;k++){
    int m=std::max(0,std::min(k,M-k)-1);
    double H=std::max(1.,(dh+rad*(one-num(std::min(1.,ct[m].h)))).l);
    double z=std::min(1.,inv(num(H)+rt(sq(num(H))-one)).h);
    double J=std::min((pi/(two*(one+rt(one-sq(num(z)))))).h,
       Jtab[std::min(JJ,(int)std::ceil((num(JJ)*sq(num(z))).h))]);
    u64 C=(u64)P1*((u64)((b[k]+P2-a[k])%P2)*g%P2)+a[k];
    if(C>sxmax*symax)throw std::runtime_error("CRT bounds");
    sum=U(sum+U(U((double)C* z)*J));
  }
  total=U(total+sum);
 }


 // I(5/4)=2^(-3/2)*integral_0^1 (1-q^2)^(-1/4) dq.
 constexpr int SQ=8192;
 I uq=num(0);
 for(int j=1;j<SQ;j++){const I q=num(j)/num(SQ);uq=uq+inv(rt(rt(one-sq(q))));}
 uq=uq/num(SQ)+num(4)/(num(3)*num(SQ)*rt(rt(inv(num(SQ)))));
 // Last summand above is 4/3 * (1/SQ)^(3/4), upper using (1-q)^(-1/4).

 const I u0mass=uq/(two*rt(two));
 constexpr int LQ=512;
 I atten=num(0);
 for(int i=0;i<LQ;i++){
   const I pa=num(i)/num(LQ),pb=num(i+1)/num(LQ);
   const I dp=(pb*pb*pb-pa*pa*pa)/num(3), gap=sq(one-pb); I z=num(0);
   for(int j=0;j<LQ;j++){
    const I va=num(j)/num(LQ),vb=num(j+1)/num(LQ);
    const I a=num(4)*pb*sq(sq(vb)), weight=rt(rt(one-sq(sq(va))));
    const I f=a/(gap+a);
    z=z+num(std::min(1.,f.h))*weight/num(LQ);
   }
   atten=atten+dp*z;
 }
 const I u3mass=two*atten/pi;
 const I umass=(u0mass+u3mass)*half;
 std::printf("spareMassUpper=%.15g attenuatedMassUpper=%.15g averagedMassUpper=%.15g\\n",u0mass.h,u3mass.h,umass.h);
 I f=num(128)*rt(pi)*umass,E=inv(rt(c)),Et=rt(rt(E)),sd=(E-inv(E))*half;
 auto ePowerQuarter=[&](int n){I a=one;for(int j=0;j<n;j++)a=a*Et;return a;};
 const I lip=sq(half*((ePowerQuarter(17)-one)/num(4.25)+(ePowerQuarter(9)-one)/num(2.25))/sd);
 double compact=(f*lip*num(total)/num((double)SCALE*SCALE)).h;
 I eps=two*p[N]/(one+sq(p[N]));
 double rim=(f/rt(two)*sq(eps)*(one+num(N)/num(47))).h;
 double base=(num(4)*rt(pi)*(one+sq(pi)/num(6))).h;
 std::printf("N=%d M=%d maxQuantSums=%llu,%llu compact=%.15g rim=%.15g exactBaseUpper=%.15g upper=%.15g\n",N,M,(unsigned long long)sxmax,(unsigned long long)symax,compact,rim,base,U(U(compact+rim)+base));
}
