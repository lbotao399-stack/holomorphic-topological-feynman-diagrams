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

int main(){
  const I one=num(1),two=num(2),half=num(.5),pi={3.141592653589793,3.141592653589794};
  constexpr int N=352, Q=512;
  I z=one;const I c=num(63)/num(64);
  for(int j=0;j<N;j++)z=z*c;
  const I htol=two*z/(one+sq(z));
  I C=one,S=num(0),cw=num(0);
  for(int j=1;j<Q;j*=2)cw=rt((one+cw)*half);
  const I sw=rt(one-sq(cw));
  I A=num(0);
  for(int j=0;j<Q;j++){
    // integrand decreasing exactly on [0,pi/2]; use upper left endpoints
    A=A+rt(rt(rt(sq(C)+sq(htol)*sq(S))))/num(Q);
    const I old=C;C=C*cw-S*sw;S=S*cw+old*sw;
  }
  const I s3=rt(num(3)), b=rt(rt(two*htol/s3))*half,far=htol*(one+s3+pi*half)/(two*pi);
  // Average rim gain: weighted integrals of r^(1+a)(.5+log 1/r)
  // contribute <= eps^a * 2/(2+a) relative to a=0.
  const I gain=A*half+b*num(8)/num(9)+far*two/num(3);
  // Directed decimal ceilings, padded beyond half the printed last digit
  // of the exact preceding heavy replay.
  const I oldRim=num(.0120845251044127), compact=num(1.54851933896664),base=num(18.75209428870560);
  const I newRim=oldRim*gain, up=base+compact+newRim;
  if(up.h>=20.31)throw std::runtime_error("claimed 20.31 target not reached");
  std::printf("epsUpper=%.15g CauchyMomentUpper=%.15g averagedRimGainUpper=%.15g newRimUpper=%.15g undampedUpper=%.15g\\n",htol.h,A.h,gain.h,newRim.h,up.h);
}
