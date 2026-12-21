#include <algorithm>
#include <cmath>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>
constexpr double eps=0x1p-49,tiny=0x1p-1022;
double dn(double x){return x-std::abs(x)*eps-tiny;}double up(double x){return x+std::abs(x)*eps+tiny;}
struct I{double l,h;};
I q(double x){return{x,x};}
I operator+(I x,I y){return{dn(x.l+y.l),up(x.h+y.h)};}
I operator-(I x,I y){return{dn(x.l-y.h),up(x.h-y.l)};}
I operator*(I x,I y){double a[]={x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h};return{dn(*std::min_element(a,a+4)),up(*std::max_element(a,a+4))};}
I inv(I x){if(x.l<=0)throw std::runtime_error("nonpositive inverse");return{dn(1/x.h),up(1/x.l)};}
I operator/(I x,I y){return x*inv(y);}
I sq(I x){double a=x.l*x.l,b=x.h*x.h;return{x.l<=0&&x.h>=0?0:dn(std::min(a,b)),up(std::max(a,b))};}
I rt(I x){if(x.h<0)throw std::runtime_error("negative radicand");return{x.l<=0?0:dn(std::sqrt(x.l)),up(std::sqrt(x.h))};}
constexpr I pi={3.141592653589793,3.141592653589794};
I one=q(1),two=q(2),half=q(.5);
double ma(I x){return std::max(std::abs(x.l),std::abs(x.h));}
I dd(I x,I p){return sq(one-p)+two*p*(one+x);}
I rho(I x,I p){return rt(one-sq(x))/(q(4)*pi*dd(x,p));}
std::array<I,4> nodeMass(double a,double b,double c,double d,int M){
 std::array<I,4> total={q(0),q(0),q(0),q(0)};
 for(int i=0;i<M;i++)for(int j=0;j<M;j++){
   // a,b,c,d are exact dyadics and all split widths are exact dyadics.
   double h=(b-a)/M,k=(d-c)/M;
   I x={a+i*h,a+(i+1)*h},p={c+j*k,c+(j+1)*k};
   I rin=rho(x,p), mid=rho(q(a+(i+.5)*h),q(c+(j+.5)*k)), D=dd(x,p),xx=one-sq(x);
   I X=q(0)-x/xx-two*p/D,XP=q(0)-(one+sq(x))/sq(xx)+q(4)*sq(p)/sq(D);
   I P=q(0)-two*(x+p)/D,PP=q(0)-two/D+q(4)*sq(x+p)/sq(D);
   double dx=ma(rin*(sq(X)+XP)),dp=ma(rin*(sq(P)+PP));
   I err=(sq(q(h))*q(dx)+sq(q(k))*q(dp))/q(24);
   I val={std::max(rin.l,(mid-err).l),std::min(rin.h,(mid+err).h)};
   if(!(val.l>0&&val.h>=val.l))throw std::runtime_error("invalid directed site mass");
   const I area=q(h)*q(k);
   total[0]=total[0]+val*area;
   I xm=q(a+(i+.5)*h),pm=q(c+(j+.5)*k);
   I f=inv(q(4)*pi*D), fm=inv(q(4)*pi*dd(xm,pm)), fX=q(0)-two*p*f/D,
     fP=q(0)-two*(x+p)*f/D, fXX=q(8)*sq(p)*f/sq(D),
     fPP=(q(8)*sq(x+p)/sq(D)-two/D)*f;
   for(int l=1;l<4;l++){
    I g,gm,GX=q(0),GP=q(0),GPP=q(0);
    if(l==1){g=half*(p+inv(p));gm=half*(pm+inv(pm));GP=half*(one-inv(sq(p)));GPP=inv(p*sq(p));}
    else if(l==2){g=half*(inv(p)-p);gm=half*(inv(pm)-pm);GP=q(0)-half*(one+inv(sq(p)));GPP=inv(p*sq(p));}
    else {g=x;gm=xm;GX=one;}
    I bulk=f*g, MX=fXX*g+two*fX*GX, MP=fPP*g+two*fP*GP+f*GPP;
    I er=(sq(q(h))*q(ma(MX))+sq(q(k))*q(ma(MP)))/q(24);
    I vi={std::max(bulk.l,(fm*gm-er).l),std::min(bulk.h,(fm*gm+er).h)};
    if(!(vi.l<=vi.h))throw std::runtime_error("invalid directed moment intersection");
    total[l]=total[l]+vi*area;
   }
 }
 return total;
}
void seg(std::vector<double>&a,double l,double h,int n){
 if(a.empty())a.push_back(l);if(a.back()!=l)throw std::runtime_error("mesh gap");
 for(int i=1;i<=n;i++)a.push_back(l+(h-l)*i/n);
}
I ch(I r){
 if(r.l<=0)throw std::runtime_error("nonpositive exponential ratio");
 I a=q(r.l),b=q(r.h), l=(a+inv(a))*half,h=(b+inv(b))*half;
 return{r.l<=1&&r.h>=1?1:std::max(1.,std::min(l.l,h.l)),std::max(l.h,h.h)};
}
I eOf(I H){H.l=std::max(H.l,1.);return inv(H+rt(sq(H)-one));}
I chordProb(I H,I mean){
 H.l=std::max(1.,H.l);
 I base=eOf(H);
 if(H.h-H.l<=1e-14)return base;
 double ln=std::max(H.l,mean.l),hn=std::min(H.h,mean.h);
 if(ln>hn)throw std::runtime_error("independent mean/range mismatch");
 I a=eOf(q(H.l)), b=eOf(q(H.h)), w=(q(H.h)-q(ln))/(q(H.h)-q(H.l));
 I s=w*a+(one-w)*b;
 return {std::max(base.l,eOf(q(hn)).l),std::min(base.h,s.h)};
}
int main(int argc,char**argv){
 int C=argc>1?atoi(argv[1]):16,M=argc>2?atoi(argv[2]):4;
 int G=argc>3?atoi(argv[3]):2,K=argc>4?atoi(argv[4]):12;
 auto ok=[](int a){return a>=1&&(a&(a-1))==0;};
 if(!ok(C)||C>64||!ok(M)||M>16||!ok(G)||G>8||K<4||K>18)
   throw std::runtime_error("bounded pair pilot");
 double delta=std::ldexp(1.0,-K);
 std::vector<double>x,p;
 for(int k=K;k>2;k--)seg(x,-1+std::ldexp(1.0,-k),-1+std::ldexp(1.0,1-k),G);
 seg(x,-.75,.75,C);
 for(int k=2;k<K;k++)seg(x,1-std::ldexp(1.0,-k),1-std::ldexp(1.0,-k-1),G);
 for(int k=K;k>2;k--)seg(p,std::ldexp(1.0,-k),std::ldexp(1.0,1-k),G);
 seg(p,.25,.75,C);
 for(int k=2;k<K;k++)seg(p,1-std::ldexp(1.0,-k),1-std::ldexp(1.0,-k-1),G);
 seg(p,1-delta,1,G);
 int X=x.size()-1,P=p.size()-1;
 if(x.front()!=-1+delta||x.back()!=1-delta||p.front()!=delta||p.back()!=1)
  throw std::runtime_error("compact coverage");
 if(X*P>24000)throw std::runtime_error("resource cap");

 std::vector<I>mass(X*P),star(X*P),U(X),F(X),V(P),rad(X*X),cf(X*X),same(P*P),opp(P*P);
 std::vector<std::array<I,3>> nm(X*P),sm(X*P);
 for(int a=0;a<X;a++)for(int b=0;b<P;b++){
  I n=q(0),w=q(0);
  std::array<I,3> nv={q(0),q(0),q(0)},wv={q(0),q(0),q(0)};
  for(int i=0;i<M;i++)for(int j=0;j<M;j++){
   const double h=(x[a+1]-x[a])/M,k=(p[b+1]-p[b])/M;
   const I t={x[a]+i*h,x[a]+(i+1)*h}, pp={p[b]+j*k,p[b]+(j+1)*k};
   const I f=inv(q(4)*pi*dd(t,pp)),area=q(h)*q(k);
   const I iz=inv(pp),ch=half*(pp+iz),sh=half*(iz-pp),v=rt(one-sq(t));
   n=n+f*v*area;
   w=w+f*ch*area;
   I a3[]={ch,sh,t};
   for(int l=0;l<3;l++){nv[l]=nv[l]+f*a3[l]*area;wv[l]=wv[l]+f*a3[l]*ch*area/v;}
  }
  mass[a*P+b]=n;star[a*P+b]=w;
  for(int l=0;l<3;l++){nm[a*P+b][l]=nv[l]/n;sm[a*P+b][l]=wv[l]/w;}
 }
 for(int a=0;a<X;a++){I A={x[a],x[a+1]};U[a]=inv(rt(one-sq(A)));F[a]=rt((one+A)/(one-A));}
 for(int a=0;a<P;a++)V[a]={p[a],p[a+1]};
 for(int a=0;a<X;a++)for(int b=0;b<X;b++){
   rad[a*X+b]=ch(F[a]/F[b]);cf[a*X+b]=U[a]*U[b];
 }
 for(int a=0;a<P;a++)for(int b=0;b<P;b++){
   same[a*P+b]=ch(V[a]/V[b])-one;opp[a*P+b]=ch(V[a]*V[b])-one;
   same[a*P+b].l=std::max(0.,same[a*P+b].l);opp[a*P+b].l=std::max(0.,opp[a*P+b].l);
 }
 I z=q(0);
 const long long N=1LL*X*P;
 if(N*N>20000000LL)throw std::runtime_error("compact pair cap");
 for(int a=0;a<X;a++)for(int b=0;b<P;b++)
 for(int c=0;c<=a;c++)for(int d=0;d<(c==a?b+1:P);d++){
   I R=rad[a*X+c], C0=cf[a*X+c];
   I rs=R+C0*same[b*P+d],ro=R+C0*opp[b*P+d];
   auto terms=[&](int j,int k){
    auto A=sm[j],B=nm[k]; I mean=A[0]*B[0]-A[2]*B[2],cross=A[1]*B[1];
    return two*star[j]*mass[k]*(chordProb(rs,mean-cross)+chordProb(ro,mean+cross));
   };
   z=z+terms(a*P+b,c*P+d);
   if(a!=c||b!=d)z=z+terms(c*P+d,a*P+b);
 }
 I k=q(delta),L=q(K)*q(7)/q(10);
 I tail_star_q=(one+sq(k))/(one-sq(k))*(L+two)*k/(q(16)*pi);
 I tail_star_t=(q(8)*k+two*pi*rt(two*k))/(q(64)*pi);
 I tail_plain=(k/half+k)/(q(4)*pi);
 I tail=tail_star_q+tail_star_t+tail_plain;
 I phys=q(8)*pi*rt(pi)*(z+I{0,tail.h});
 printf("X=%d P=%d micros=%d; exact physical orientation two q signs each\n",X,P,M*M);
 printf("compact Bstar [%.17g,%.17g] omitted upper %.17g\n",z.l,z.h,tail.h);
 printf("physical 8*pi*sqrt(pi)*Bstar [%.17g,%.17g]\n",phys.l,phys.h);
}
