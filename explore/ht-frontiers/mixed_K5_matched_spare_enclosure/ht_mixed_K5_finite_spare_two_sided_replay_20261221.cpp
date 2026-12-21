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


I pi={3.141592653589793,3.141592653589794},one=num(1),two=num(2),half=num(.5);
I p4(I a,int n){I z=one;while(n--)z=z*rt(rt(a));return z;}
I limlog(I a){
 // log(1/a)=2 atanh((1-a)/(1+a)) with positive geometric remainder
 I v=(one-a)/(one+a),p=v,t=num(0);
 if(v.l<0||v.h>=1)throw std::runtime_error("log domain");
 for(int j=0;j<192;j++){t=t+p/num(2*j+1);p=p*sq(v);}
 I tail=two*p/(num(385)*(one-sq(v)));
 return two*t+I{0,tail.h};
}
I expCap(I x){
 if(x.l<0||x.h>1)throw std::runtime_error("exp domain");
 I t=one,s=one;
 for(int k=1;k<=12;k++){t=t*x/num(k);s=s+t;}
 I tail=(t*x/num(13))/(one-x/num(14));
 return s+I{0,tail.h};
}
struct Out{I total,low,main,ann,flank,opp;};
Out calc(I h,I eta,I d){
 if(h.h>=eta.l||eta.h>=1||d.l<=0||d.h>=.5)throw std::runtime_error("cutoff domain");
 const I B=num(.01364105648458025); // previous directed normalized pair coefficient
 const I K=num(.15372523759298970); // archived complete balanced kept-pair charge
 const I pref=num(128)*rt(pi), s2=rt(two), s3=rt(num(3)), b=rt(one-sq(h));
 const I far=(one+s3+pi*half)/(two*pi);
 // Upper envelope of balanced spare radial density: a+b*sqrt(r)+c*r.
 const I A=half/s2, C=(half*rt(two/s3))/s2, E=far/s2;
 const I h15=h*rt(h),h25=h15*h,h3=sq(h)*h,h35=h25*h;
 const I M=A*h+C*num(2)/num(3)*h15+E*half*sq(h);
 const I W=A*num(2)/num(5)*h25+C*h3/num(3)+E*num(2)/num(7)*h35;
 const I moment=(num(3)/(two*eta)-two+eta*half-limlog(eta))/s2;
 const I transferWeighted=num(2)*s2*moment;
 // Integrate the explicit positive retained attenuation polynomial below 1/4.
 const I S=num(.25), aa[3]={half,half*p4(two/s3,1),far};
 const int u[3]={0,1,4};I lp=num(0);
 for(int i=0;i<3;i++){
   I alpha=num(2)+num(u[i])/num(4), v=p4(eta,8+u[i])/alpha;
   I z=v*limlog(S);
   z=z+aa[0]*v*(limlog(eta/S)+inv(alpha));
   for(int j=1;j<3;j++){
     I beta=num(u[j])/num(4);
     z=z+aa[j]*v*((p4(S,u[j])-p4(eta,u[j]))/beta+p4(eta,u[j])/(alpha+beta));
   }
   lp=lp+aa[i]*z;
 }
 const I p0=s2*lp;
 const I extra=(sq(eta)*half-sq(sq(eta))/num(4))/s2;
 const I low=pref*M*(pi*num(.25)*p0+inv(pi)*extra);
 // Main angular sector |theta-pi|<=d, retained heights >=eta.
 const I c0=inv(two*(one+b*(one-sq(d)*half)));
 const I kappa=b*(one-sq(d)/num(12));
 const I r0=sq(h/eta), L=inv((one-two*r0)*(one-two*r0/sq(one-two*r0)));
 const I exp8=expCap((num(3)*half*d/eta)/num(8));
 const I slope=(sq(sq(sq(exp8)))/(one-d)-one)/d;
 const I tilt=one+slope*h/(pi*rt(kappa));
 const I main=pref*B*h*rt(c0)*half/rt(kappa)
             *L*rt(L)*tilt*pi/(num(4)*(one-r0));
 // d<|theta-pi|<=pi/3: explicit upper for the three Poisson factors.
 const I ca=inv(two*(one+b*half)), c5a=inv(two*(one-s3*half)), ka=b*(one-sq(pi)/num(108));
 const I ann=pref*K*(two/pi)*p4(ca,5)*p4(inv(ka),5)*c5a
            *num(4)/num(3)/(d*rt(d))*num(2)/num(5)*h25;
 // pi/3<|theta-pi|<=pi/2: integrate full P5 azimuth mass pi,
 // and use actual transfer with P3/P0<=3.
 const I flank=pref*p4(inv(two),1)*transferWeighted*p4(num(3),3)*h3/num(3);
 // opposite hemisphere: transfer with P3/P0<=1, use whole radial density.
 const I opp=pref*transferWeighted*W;
 return{low+main+ann+flank+opp,low,main,ann,flank,opp};
}
I lower(I h,I eta){
 const I d=one,B=num(.01346777840468524),a2=sq(h/eta), c=two/(one+rt(one-sq(h)));
 const I kept=B-num(.25)*sq(eta)*(limlog(eta)+half);
 const I angular=h*pi/(two*c*rt(c))-sq(sq(h))/(num(6)*d*sq(d))
        -(one+num(3)*half/eta)*sq(h)/(two*c);
 const I l=inv(one+two*a2);
 if(kept.l<=0||angular.l<=0||a2.h>=one.h)return num(0);
 return num(128)*rt(pi)*kept*l*rt(l)*pi/num(4)*(one-a2/num(4))*angular/(two*pi);
}
int main(){
 for(int D:{100,200,500,1000,2000}){
  I h=one/num(D);
  Out best{};best.total.h=1e100;int bi=0,bj=0;
  for(int i=24;i<=200;i+=2)for(int j=5;j<=155;j++){
    if(3*j>=16*i||i>=250||i<=2*1000./D)continue;
    Out z=calc(h,num(i)/num(1000),num(j)/num(1000));
    if(z.total.h<best.total.h){best=z;bi=i;bj=j;}
  }
  I bestLo=num(0);int ii=0;
  for(int i=4;i<180;i++){I z=lower(h,num(i)/num(1000));if(z.l>bestLo.l){ii=i;bestLo=z;}}
  printf("h=1/%d lower %.17g at eta=%d/1000\n",D,bestLo.l,ii);
  printf("h=1/%d eta=%d/1000 d=%d/1000 finite spare upper %.17g pieces %.17g %.17g %.17g %.17g %.17g\n",
         D,bi,bj,best.total.h,best.low.h,best.main.h,best.ann.h,best.flank.h,best.opp.h);
 }
}
