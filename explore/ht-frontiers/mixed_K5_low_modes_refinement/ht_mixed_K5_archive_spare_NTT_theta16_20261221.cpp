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
constexpr int M=1024,N=352,SCALE=1000000000;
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
int main(int argc,char**argv){
 if(argc<4||(argc-1)%3)throw std::runtime_error("archive i j k triples required");
 bool extra[22][22][32]={};
 for(int c=1;c<argc;c+=3){
   int i=std::stoi(argv[c]),j=std::stoi(argv[c+1]),k=std::stoi(argv[c+2]);
   if(i<0||i>=352||i%16||j<0||j>=352||j%16||k<0||k>=1024||k%32)
     throw std::runtime_error("unaligned archive block");
   if(extra[i/16][j/16][k/32]) throw std::runtime_error("duplicate archive block");
   extra[i/16][j/16][k/32]=true;
 }

 constexpr int RB=16,AB=32,NR=(N+RB-1)/RB,NA=M/AB;
 std::vector<double> block(NR*NR*NA,0.);
 const I one=num(1),two=num(2),half=num(.5),pi={3.141592653589793,3.141592653589794},c=num(63)/num(64);
 std::array<I,M+1> ct,st;
 I cw=num(-1);for(int j=1;j<M/2;j*=2)cw=rt((one+cw)*half);
 I sw=rt(one-sq(cw));
 ct[0]=one;st[0]=num(0);
 for(int j=0;j<M;j++){ct[j+1]=ct[j]*cw-st[j]*sw;st[j+1]=st[j]*cw+ct[j]*sw;if((j+1)%(M/4)==0){int k=(j+1)/(M/4);ct[j+1]=num(k==2?-1:(k==4?1:0));st[j+1]=num(k==1?1:(k==3?-1:0));}}

 std::array<I,M+1> ca,sa;const I c0=rt((one+cw)*half),s0=rt(one-sq(c0));
 ca[0]=one;sa[0]=num(0);
 for(int j=0;j<M;j++){ca[j+1]=ca[j]*c0-sa[j]*s0;sa[j+1]=sa[j]*c0+ca[j]*s0;if(j+1==M/2){ca[j+1]=num(0);sa[j+1]=one;}if(j+1==M){ca[j+1]=num(-1);sa[j+1]=num(0);}}
 std::array<I,N+1> p,chor,shor;
 p[0]=one;for(int i=1;i<=N;i++)p[i]=p[i-1]*c;
 for(int i=0;i<=N;i++){I A=inv(p[i]);chor[i]=(A+p[i])*half;shor[i]=(A-p[i])*half;shor[i].l=std::max(0.,shor[i].l);}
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

 // Exact transverse marginal for the balanced u profile:
 // dMu = sqrt(cos theta) dtheta/(2 sqrt(2)), theta in [0,pi/2].
 constexpr int TL=512,TC=1024;
 I cw0=num(0);for(int j=1;j<TL;j*=2)cw0=rt((one+cw0)*half);
 const I sw0=rt(one-sq(cw0)), angled=pi/(num(4*TL)*rt(two));
 std::array<I,TL+1> cq;I sx=num(0);cq[0]=one;
 for(int j=0;j<TL;j++){cq[j+1]=cq[j]*cw0-sx*sw0;sx=sx*cw0+cq[j]*sw0;}
 cq[TL]=num(0);
 std::array<double,TL> weights, attenWeights;
 for(int j=0;j<TL;j++){
   weights[j]=(angled*rt(cq[j])).h;
   const I rl=num(std::max(0.,cq[j+1].l));
   double v=0.;
   for(int h=0;h<TL;h++){
     const I x=rl*num(std::max(0.,cq[TL-h].l))/num(cq[h].h);
     const I p=inv(rt(one+sq(x))+x);
     v=U(v+(p*p*p).h);
   }
   attenWeights[j]=U(weights[j]*std::min(1.,U(v/TL)));
 }
 std::array<double,TC> mx,my,tx,ty;
 double mixU=0.,mix3=0., ux=0.,uy=0.,vx=0.,vy=0.;
 for(int i=0;i<TC;i++){
   const I ra=num(i)/num(TC),rb=num(i+1)/num(TC);
   double q=0.,q3=0.,ax=0.,ay=0.,bx=0.,by=0.;
   for(int j=0;j<TL;j++){
     double f=1.;bool upper=false,lower=false;
     if(cq[j].h<ra.l){f=std::min(1.,(num(cq[j].h)/num(ra.l)).h);upper=true;}
     else if(cq[j+1].l>rb.h){f=std::min(1.,(num(rb.h)/num(cq[j+1].l)).h);lower=true;}
     double fx=1.,fy=1.;
     if(upper||lower){
        const I z=num(f),w=rt(rt(z)),v=rt(w), x9=z*v;
        fx=std::min(1.,upper?(z*rt(z)*w*v).h:x9.h);
        fy=std::min(1.,upper?(rt(z)*w).h:(sq(z)*w).h);
     }
     ax=U(ax+U(weights[j]*fx));ay=U(ay+U(weights[j]*fy));
     bx=U(bx+U(attenWeights[j]*fx));by=U(by+U(attenWeights[j]*fy));
     q=U(q+U(weights[j]*f));
     q3=U(q3+U(attenWeights[j]*f));
   }
   mx[i]=ax;my[i]=ay;tx[i]=bx;ty[i]=by;
   mixU=std::max(mixU,q); mix3=std::max(mix3,q3);
   ux=std::max(ux,ax);uy=std::max(uy,ay);vx=std::max(vx,bx);vy=std::max(vy,by);
 }
 mixU=std::min(mixU,((two*num(ux)+num(uy))/num(3)).h);
 mix3=std::min(mix3,((two*num(vx)+num(vy))/num(3)).h);
 const I umass=(num(std::min(mixU,u0mass.h))+num(std::min(mix3,u3mass.h)))*half;
 std::printf("transverseHolderSpareMassUpper=%.15g attenuatedTransverseUpper=%.15g\\n",mixU,mix3);
 std::printf("spareMassUpper=%.15g attenuatedMassUpper=%.15g averagedMassUpper=%.15g\\n",u0mass.h,u3mass.h,umass.h);

 constexpr int PC=184,LC=384,HT=256,HP=192, PS=4;
 static_assert(HP%PS==0);
 std::array<I,2*PC+1> ps;ps[PC]=one;
 const I cr=num(31)/num(32);
 for(int i=1;i<=PC;i++){ps[PC-i]=ps[PC-i+1]*cr;ps[PC+i]=inv(ps[PC-i]);}
 std::array<std::vector<double>,8*PS> Fxc,Fyc; for(int i=0;i<8*PS;i++){Fxc[i].resize((2*PC)*LC);Fyc[i].resize((2*PC)*LC);}
 // HT and HP grids use rational subpanels of [0,pi/2], from a finer dyadic trig table.
 auto cosRange=[&](int j,int n){const int a=j*TL/n,b=(j*TL+n-1)/n;return I{cq[b].l,cq[a].h};};
 std::array<double,HT> wT,rloT,rhiT;
 std::array<I,HP> tanL,tanH;
 for(int j=0;j<HT;j++){rloT[j]=std::max(0.,cosRange(j+1,HT).l);rhiT[j]=std::min(1.,cosRange(j,HT).h);
    wT[j]=(pi*rt(num(rhiT[j]))/(num(4*HT)*rt(two))).h;}
 for(int k=0;k<HP;k++){
   tanL[k]=num(std::max(0.,cosRange(HP-k,HP).l))/num(cosRange(k,HP).h);
   tanH[k]=k+1<HP?num(cosRange(HP-k-1,HP).h)/num(cosRange(k+1,HP).l):num(0);
 }
 std::array<std::array<double,HT>,LC> loKernelX,loKernelY;
 for(int l=0;l<LC;l++)for(int j=0;j<HT;j++){
   const I ra=num(l)/num(LC),rb=num(l+1)/num(LC);
   bool up=rhiT[j]<ra.l,dn=rloT[j]>rb.h;I z=one;
   if(up)z=num(std::min(1.,(num(rhiT[j])/num(ra.l)).h));
   if(dn)z=num(std::min(1.,(num(rb.h)/num(rloT[j])).h));
   const I q=rt(rt(z)),v=rt(q);
   loKernelX[l][j]=std::min(1.,up?(z*rt(z)*q*v).h:dn?(z*v).h:1.);
   loKernelY[l][j]=std::min(1.,up?(rt(z)*q).h:dn?(sq(z)*q).h:1.);
 }
 auto euPos=[&](I v){return rt(one+sq(v))+v;};
 auto pow3Cap=[&](I v){return std::min(1.,(v*v*v).h);};
 for(int i=0;i<2*PC;i++){
   const I pp0=num(ps[i].l);

   std::array<std::array<double,HT>,4*PS> Wp,Wm;
   for(int j=0;j<HT;j++){
    const I tLo=rt(one-sq(num(rhiT[j]))),tHi=rt(one-sq(num(rloT[j])));
    double cp[4*PS]={},cm[4*PS]={};
    for(int k=0;k<HP;k++){
       const I ylo=num(rloT[j])*tanL[k],yhi=num(rhiT[j])*tanH[k];
       const double Fp=k+1==HP?1.:pow3Cap(euPos(yhi)/pp0);
       const double Fm=pow3Cap(inv(euPos(ylo))/pp0);
       const double zLo=k+1==HP?0.:(tLo/rt(one+sq(yhi))).l;
       const double zHi=std::min(1.,(tHi/rt(one+sq(ylo))).h);
       for(int orient=0;orient<2;orient++){
          const int ls=(j>=HT/2?2*PS:0)+orient*PS+k*PS/HP;
          const I sSum=num(orient?Fm:Fp)*half;
          cp[ls]=U(cp[ls]+(sSum*(one+num(zHi))*half).h);
          cm[ls]=U(cm[ls]+(sSum*(one-num(zLo))*half).h);
       }
    }
    for(int ls=0;ls<4*PS;ls++){
      const double Mx=1./(2*PS);
      Wp[ls][j]=U(wT[j]*std::min(Mx,U(cp[ls]/HP)));
      Wm[ls][j]=U(wT[j]*std::min(Mx,U(cm[ls]/HP)));
    }
   }
   for(int l=0;l<LC;l++){
      double ax[8*PS]={},ay[8*PS]={}; const double rCenter=(num(l+1)/num(LC)).h;
      for(int j=0;j<HT;j++){
        const I Z=num(std::max(rCenter,rhiT[j])), V3=Z*Z*Z;
        for(int ls=0;ls<4*PS;ls++){
          const double w0=(num(Wp[ls][j])+num(Wm[ls][j])*V3).h;
          const double w1=(num(Wm[ls][j])+num(Wp[ls][j])*V3).h;
          ax[2*ls]=U(ax[2*ls]+U(w0*loKernelX[l][j]));ay[2*ls]=U(ay[2*ls]+U(w0*loKernelY[l][j]));
          ax[2*ls+1]=U(ax[2*ls+1]+U(w1*loKernelX[l][j]));ay[2*ls+1]=U(ay[2*ls+1]+U(w1*loKernelY[l][j]));
        }
      }
      for(int sign=0;sign<8*PS;sign++){Fxc[sign][i*LC+l]=ax[sign];Fyc[sign][i*LC+l]=ay[sign];}
   }
 }

 // Independent exact Fermi-distance upper table. Clip only spare bins with
 // unbounded endpoint coordinates and pay their full analytic masses.
 constexpr int KS=44, KV=40, US=64, UV=48;
 static_assert(US%PS==0);
 const I kc=num(7)/num(8);
 std::array<I,2*KS+1> cp0;cp0[KS]=one;
 for(int j=1;j<=KS;j++){cp0[KS-j]=cp0[KS-j+1]*kc;cp0[KS+j]=inv(cp0[KS-j]);}
 auto sint=[&](int j,int m){
    const int a=(m-j)*TL/m,b=((m-j)*TL+m-1)/m;
    return I{std::max(0.,cq[b].l),std::min(1.,cq[a].h)};
 };
 auto cost=[&](int j,int m){
    const int a=j*TL/m,b=(j*TL+m-1)/m;
    return I{std::max(0.,cq[b].l),std::min(1.,cq[a].h)};
 };
 // Exact product interior: original 48x64 base rectangles, with the
 // last bin on each axis subdivided seven levels. Add the distinct
 // whole physical spare-height bound outside this replay, once.
 struct BinF{int a,b,den;};
 auto binsF=[](int n){
   std::vector<BinF>v;
   for(int i=0;i<n-1;i++)v.push_back({i,i+1,n});
   for(int k=1;k<=7;k++){int d=n*(1<<k);v.push_back({d-2,d-1,d});}
   return v;
 };
 constexpr int TF=8192;
 std::array<I,TF+1> Cfine;
 I cwF=num(0);for(int j=1;j<TF;j*=2)cwF=rt((one+cwF)*half);
 const I swF=rt(one-sq(cwF));I sinF=num(0);Cfine[0]=one;
 for(int j=0;j<TF;j++){Cfine[j+1]=Cfine[j]*cwF-sinF*swF;sinF=sinF*cwF+Cfine[j]*swF;}
 Cfine[TF]=num(0);
 auto CF=[&](int n,int d){
   int a=n*TF/d,b=(n*TF+d-1)/d;
   return I{std::max(0.,Cfine[b].l),std::min(1.,Cfine[a].h)};
 };
 auto SF=[&](int n,int d){return CF(d-n,d);};
 const I cutTheta=pi/num(2*UV*(1<<7)),cutPsi=pi/num(2*US*(1<<7));
 // sin(delta)<=delta; tan(delta)<=delta/(1-delta^2/2).
 if(cutTheta.h>=.0005||(cutPsi/(one-sq(cutPsi)*half)).h>=.0005)
    throw std::runtime_error("physical spare-tail cover exceeds h=1/2000");
 struct FU{I p,v,R;double mass;int ls;};
 std::vector<FU> uf;
 for(const auto& a:binsF(UV)){
   const I r={CF(a.b,a.den).l,CF(a.a,a.den).h},t={SF(a.a,a.den).l,SF(a.b,a.den).h};
   const I v=(one+t)/r;
   for(const auto& b:binsF(US)){
     const double wt=(pi*num((a.b-a.a)*(b.b-b.a))*rt(num(r.h))/(num(8)*num(a.den)*num(b.den)*rt(two))).h;
     const I psi={SF(b.a,b.den).l,SF(b.b,b.den).h},cpsi={CF(b.b,b.den).l,CF(b.a,b.den).h};
     const I U0=r*psi/cpsi, ch=rt(one+sq(U0)), pz=ch+U0;
     const I z=t/ch;
     const double wp=(num(wt)*half*(one+num(std::min(1.,z.h)))).h;
     const double wm=(num(wt)*half*(one-num(std::max(0.,z.l)))).h;
     if(b.a*PS/b.den!=(b.b*PS-1)/b.den)throw std::runtime_error("nonaligned sign stratum");
     if(a.a*2/a.den!=(a.b*2-1)/a.den)throw std::runtime_error("nonaligned transverse stratum");
     const int positive=b.a*PS/b.den+2*PS*(a.a*2/a.den);
     uf.push_back({pz,v,r,wp,positive});uf.push_back({inv(pz),v,r,wp,PS+positive});
     uf.push_back({pz,inv(v),r,wm,positive});uf.push_back({inv(pz),inv(v),r,wm,PS+positive});
   }
 }
 std::printf("physical-spare restricted archive: %zu sign rectangles; residual theta psi gaps %g,%g\n",uf.size(),cutTheta.h,cutPsi.h);
 const size_t FK=2*KS*KV*(8*PS);
 std::vector<double> FERx(FK),FERy(FK),FERxc(FK),FERyc(FK);
 std::array<double,2> uThetaUpper={};
 for(int j=0;j<HT;j++)uThetaUpper[j>=HT/2]=U(uThetaUpper[j>=HT/2]+wT[j]);
 auto gap=[](I a,I b){
    double z=1.;
    if(a.l>b.h)z=std::max(1.,D(a.l/b.h));else if(b.l>a.h)z=std::max(1.,D(b.l/a.h));
    const double d=std::max(0.,D(z-1));
    return std::max(0.,D(D(d*d)/U(2*z)));
 };

 auto coupled=[&](double A,double B,double qlo,double qhi){
    // H_-(d)=B+A(cosh(d)-1) has A,B exact directed lower constants.
    auto fixed=[&](double q){
      const double r=q>=1?q:std::max(1.,D(1/q));
      const double D0=std::max(0.,D(r-1.)),g=std::max(0.,D(D(D0*D0)/U(2*r)));
      const double H=std::max(1.,D(B+D(A*g))),h2=std::max(0.,D(D(H*H)-1));
      return std::min(1.,U(q/D(H+D(std::sqrt(h2)))));
    };
    if(qhi<=1)return fixed(qhi);
    const double q0=std::max(1.,qlo);
    const I G=num(A)-num(B);
    if(G.h<=0)return fixed(qhi);
    if(G.l<=0){
       const double r=q0,d0=std::max(0.,D(r-1.)),gg=std::max(0.,D(D(d0*d0)/U(2*r)));
       const double H=std::max(1.,D(B+D(A*gg))),h2=std::max(0.,D(D(H*H)-1));
       return std::min(1.,U(qhi/D(H+D(std::sqrt(h2)))));
    }
    const I T=(sq(num(A))+sq(G)-one)/(two*num(A)*G);
    const I C0=(num(q0)+inv(num(q0)))*half,C1=(num(qhi)+inv(num(qhi)))*half;
    if(C0.l>=T.h)return fixed(q0); // derivative nonpositive after the maximizer
    if(C1.h<=T.l)return fixed(qhi); // derivative nonnegative before the maximizer
    const double W=std::max(1.,T.l), qstar=std::max(1.,(num(W)+rt(sq(num(W))-one)).l);
    const double denom=std::max(1.,(num(A)-G/num(qstar)).l);
    return std::min(1.,U(1/denom));
 };
 for(int i=0;i<2*KS;i++)for(int j=0;j<KV;j++){
   const I kjP={cp0[i].l,cp0[i+1].h},r={cost(j+1,KV).l,cost(j,KV).h},t={sint(j,KV).l,sint(j+1,KV).h};
   // For the outermost retained transverse bin the exact Fermi box reaches
   // infinity; fall back to the accepted signed-side proof in that bin.
   if(r.l<=0){for(int a=0;a<8*PS;a++){const int k=(i*KV+j)*8*PS+a;FERx[k]=FERy[k]=FERxc[k]=FERyc[k]=(num(uThetaUpper[a/(4*PS)])*num(1./(2*PS))).h;}continue;}
   const I v0=(one+t)/r;
   for(int sg=0;sg<2;sg++){
      const I kjV=sg?inv(v0):v0;
      double ax[4*PS]={},ay[4*PS]={},
             xc[4*PS]={},yc[4*PS]={};
      for(const FU&u:uf){

        const double dv=gap(kjV,u.v), A=std::max(1.,D(1/U(r.h*u.R.h))), B=std::max(1.,D(1+dv));
        const double t0=coupled(A,B,D(u.p.l/kjP.h),U(u.p.h/kjP.l));
        const double t=U(t0*U(std::sqrt(t0)));
        const double qx=U(u.R.h/r.l),qy=U(r.h/u.R.l);

        const double rx2=U(std::sqrt(qx)),rx4=U(std::sqrt(rx2)),rx8=U(std::sqrt(rx4));
        const double ry2=U(std::sqrt(qy)),ry4=U(std::sqrt(ry2));
        const double fx=std::min(1.,U(t*U(rx4*rx8))),fy=std::min(1.,U(t*U(ry2*ry4)));

        auto maxGap=[](I a,I b){
          const double q=std::max({1.,U(a.h/b.l),U(b.h/a.l)}),d=U(q-1);
          return U(U(d*d)/D(2*q));
        };
        const double Hv=U(U(1+maxGap(kjV,u.v))+U(maxGap(kjP,u.p)/D(r.l*u.R.l)));
        const double eLo=D(1/U(Hv+U(std::sqrt(std::max(0.,U(U(Hv*Hv)-1))))));
        const double dvLo=gap(kjV,u.v), dsLo=gap(kjP,u.p), ALo=std::max(1.,D(1/U(r.h*u.R.h)));
        const double Hl=std::max(1.,D(D(1+dvLo)+D(dsLo*ALo)));
        const double eHi=std::min(1.,U(1/D(Hl+D(std::sqrt(std::max(0.,D(D(Hl*Hl)-1)))))));
        const I ml=num(std::max(0.,D(eLo*eLo))), ml2=ml*ml, ml3=ml2*ml, ml4=ml2*ml2;
        const double pen=std::min(1.,(num(1)-ml/num(8)-ml2/num(64)-num(5)*ml3/num(1024)-num(35)*ml4/num(16384)).h);
        ax[u.ls]=U(ax[u.ls]+U(fx*u.mass));
        ay[u.ls]=U(ay[u.ls]+U(U(fy*U(U(pen*pen)*pen))*u.mass));
        xc[u.ls]=U(xc[u.ls]+U(U(fx*U(eHi*U(std::sqrt(eHi))))*u.mass));
        // The pair correction retains the degree-four positive modulus majorant, cubed.
        // Untabled remainder above still uses the entire positive stratum mass.
        const double penC=std::min(1.,(num(1)-ml/num(4)-num(5)*ml2/num(128)-num(7)*ml3/num(512)-num(105)*ml4/num(16384)).h);
        yc[u.ls]=U(yc[u.ls]+U(U(U(fy*U(U(eHi*eHi)*eHi))*U(U(penC*penC)*penC))*u.mass));
      }
      for(int ls=0;ls<4*PS;ls++){const int k=(i*KV+j)*(8*PS)+2*ls+sg;FERx[k]=ax[ls];FERy[k]=ay[ls];FERxc[k]=xc[ls];FERyc[k]=yc[ls];}
   }
 }


 // Regression-safe totality of the four certified supplier tables.
 // In particular last transverse bins have full stratum ceilings, not zero.
 for(const auto* p:{&FERx,&FERy,&FERxc,&FERyc}) {
     if(p->size()!=FK)throw std::runtime_error("supplier table wrong shape");
     for(double x:*p)if(!(x>0.&&std::isfinite(x)))throw std::runtime_error("missing supplier upper at a stratum head");
 }
 constexpr int modesForSpare=4*PS;
 std::array<std::vector<V>,modesForSpare> AA1,AA2,BB1,BB2;
 __uint128_t maxCRT=0;
 auto prep=[&](int which,int mode){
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

    const I wy=y0*rt(rt(r/(two*rt(A))));
    const I rl=two*p[i+1]/(one+sq(p[i+1])),rh=two*p[i]/(one+sq(p[i])),
      bl=(one-sq(p[i]))/(one+sq(p[i])),bh=(one-sq(p[i+1]))/(one+sq(p[i+1]));
    const double cmin=(j==M/4-1||j==M/4||j==3*M/4-1||j==3*M/4)?0:
       std::max(0.,std::min({std::max(ct[j].l,-ct[j].h),std::max(ct[j+1].l,-ct[j+1].h)}));
    const I Ahi=one-sq(bl*num(cmin)),Alo=one-sq(bh*num(C));
    const double l=std::max(0.,(rl/rt(Ahi)).l),h=std::min(1.,(rh/rt(Alo)).h);
    int ra=std::max(0,std::min(LC-1,(int)std::floor(D(l*LC)))),
        rb=std::max(0,std::min(LC-1,(int)std::floor(U(h*LC))));

    const double cosl=std::min(ct[j].l,ct[j+1].l);
    const I pcl=bh*num(cosl),pcu=bl*num(cosl);
    const double xx=cosl<0?pcl.l:pcu.l;
    const double pl=(rt((one+num(xx))/(one-num(xx)))).l;
    int pcidx=0;while(pcidx+1<2*PC && ps[pcidx+1].h<=pl)pcidx++;
    if(ps[pcidx].l>pl)throw std::runtime_error("longitudinal grid misses a retained cell");

    double ax=0.,ay=0.;
    const I scaleP=num(std::max(1.,(num(ps[pcidx+1].h)/num(pl)).h));
    const I scale3=scaleP*scaleP*scaleP;
    const int sign=2*which+(j<M/2?0:1);
    for(int k=ra;k<=rb;k++){
       double x0=Fxc[sign][pcidx*LC+k],y0=Fyc[sign][pcidx*LC+k];
       if(pcidx+1<2*PC){x0=std::min(x0,(scale3*num(Fxc[sign][(pcidx+1)*LC+k])).h);y0=std::min(y0,(scale3*num(Fyc[sign][(pcidx+1)*LC+k])).h);}
       ax=std::max(ax,x0);ay=std::max(ay,y0);
    }
    const double ph=(rt((one+num(std::max((bh*num(std::max(ct[j].h,ct[j+1].h))).h,(bl*num(std::max(ct[j].h,ct[j+1].h))).h)))/(one-num(std::max((bh*num(std::max(ct[j].h,ct[j+1].h))).h,(bl*num(std::max(ct[j].h,ct[j+1].h))).h))))).h;
    int ka=0,kb=2*KS-1,va=0,vb=KV-1;
    while(ka<2*KS-1&&cp0[ka+1].h<pl)ka++;
    while(kb>0&&cp0[kb].l>ph)kb--;
    while(va<KV-1&&cost(va+1,KV).l>h)va++;
    while(vb>0&&cost(vb,KV).h<l)vb--;
    double ferrX=0.,ferrY=0.;
    if(ka<=kb&&va<=vb&&pl>=cp0[0].h&&ph<=cp0[2*KS].l){
       for(int ii=ka;ii<=kb;ii++)for(int jj=va;jj<=vb;jj++){int f=(ii*KV+jj)*(8*PS)+sign;ferrX=std::max(ferrX,mode?FERxc[f]:FERx[f]);ferrY=std::max(ferrY,mode?FERyc[f]:FERy[f]);}
       if(ferrX>0&&ferrY>0){ax=std::min(ax,ferrX);ay=std::min(ay,ferrY);}
    }
    auto cbrtUp=[](double v){double z=U(U(std::cbrt(v)));while(D(D(z*z)*z)<v)z=U(z);return z;};
    const I x=wy*sq(num(cbrtUp(ax))),y=wy*num(cbrtUp(ay));
    unsigned ix=(unsigned)std::ceil((x*num(SCALE)).h),iy=(unsigned)std::ceil((y*num(SCALE)).h);
    sx+=ix;sy+=iy;X1[i][j]=ix%P1;Y1[i][j]=iy%P1;X2[i][j]=ix%P2;Y2[i][j]=iy%P2;
   }
   sxmax=std::max(sxmax,sx);symax=std::max(symax,sy);
   T1.run(X1[i],false);T1.run(Y1[i],false);T2.run(X2[i],false);T2.run(Y2[i],false);
 }
 if((__uint128_t)sxmax*symax>=(u64)P1*P2 || (u64)P1*P2<=(u64)P1)throw std::runtime_error("CRT mass wrap");
 maxCRT+=(__uint128_t)sxmax*symax;
 AA1[which].assign(X1.begin(),X1.end());AA2[which].assign(X2.begin(),X2.end());
 BB1[which].assign(Y1.begin(),Y1.end());BB2[which].assign(Y2.begin(),Y2.end());
 std::printf("fused row preparation stratum=%d rowSums=%llu,%llu\n",which,(unsigned long long)sxmax,(unsigned long long)symax);
 std::fflush(stdout);
 };
 for(int st=0;st<modesForSpare;st++)prep(st,0);
 if(maxCRT>=(__uint128_t)P1*P2)throw std::runtime_error("summed CRT mass wrap");
 NTT<P1> T1;NTT<P2>T2;
 const int mode=0;
 unsigned g=powmod<P2>(P1,P2-2);
 constexpr int JJ=2048,JJQ=256;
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
  for(int k=0;k<M;k++){
    int mk=(M-k)%M;u64 v1=0,v2=0;
    for(int st=0;st<modesForSpare;st++){
      v1+=(u64)AA1[st][i][k]*BB1[st][j][mk]%P1;
      v2+=(u64)AA2[st][i][k]*BB2[st][j][mk]%P2;
    }
    a[k]=v1%P1;b[k]=v2%P2;
  }
  T1.run(a,true);T2.run(b,true);
  const I dh=chor[std::max(0,std::abs(i-j)-1)],rad=shor[i]*shor[j];

  std::array<double,M+1> kernel;
  for(int m=0;m<=M;m++){
    double H=std::max(1.,(dh+rad*(one-num(std::min(1.,ca[m].h)))).l);
    double z=std::min(1.,inv(num(H)+rt(sq(num(H))-one)).h);
    if(!mode) kernel[m]=(num(z)*pi/num(4)).h;
    else kernel[m]=(sq(num(z))*pi/(num(4)*sq(one+rt(one-sq(num(z)))))).h;
  }
  double sum=0.;
  for(int k=0;k<M;k++){
    const int j0=std::min(k,M-k);
    double K;
    if(j0==0) K=U(U(.75*kernel[0])+U(.25*kernel[1]));
    else if(j0==M/2) K=U(U(.25*kernel[M-2])+U(.75*kernel[M-1]));
    else K=U(U(U(.125*kernel[2*j0-2])+U(.375*kernel[2*j0-1]))+
              U(U(.375*kernel[2*j0])+U(.125*kernel[2*j0+1])));
    u64 C=(u64)P1*((u64)((b[k]+P2-a[k])%P2)*g%P2)+a[k];
    if(C>maxCRT)throw std::runtime_error("CRT bounds");
    double term=U(U((double)C)*K);
    const bool xa=i>=64&&i<80,xb=i>=48&&i<64,ya=j>=64&&j<80,yb=j>=48&&j<64;
    const bool old9=((xa||xb)&&(ya||yb)&&(k<32||k>=992))||(xb&&yb&&k>=32&&k<64);
    const bool xc=i>=80&&i<96,yc=j>=80&&j<96;
    const bool new9=((xc&&(yc||ya))||(xa&&yc))&&(k<32||k>=992)
      ||(xa&&ya&&((k>=32&&k<64)||(k>=960&&k<992)))||(xb&&yb&&k>=960&&k<992);
    const bool added=extra[i/16][j/16][k/32];
    if((old9&&new9)||(added&&(old9||new9)))throw std::runtime_error("non-disjoint compact replacement masks");
    if(!(old9||(!mode&&(new9||added))))sum=U(sum+term);
    int iz=((i/RB)*NR+j/RB)*NA+k/AB;
    block[iz]=U(block[iz]+term);
  }
  total=U(total+sum);
 }
 const double total0=total;
 std::printf("fused positive mode0 raw %.17g\n",total0);
 I f=num(128)*rt(pi)*umass,E=inv(rt(c)),Et=rt(rt(E)),sd=(E-inv(E))*half;
 auto ePowerQuarter=[&](int n){I a=one;for(int j=0;j<n;j++)a=a*Et;return a;};
 const I lip=sq(half*((ePowerQuarter(17)-one)/num(4.25)+(ePowerQuarter(9)-one)/num(2.25))/sd);
 double compact=(num(128)*rt(pi)*lip*num(total)/num((double)SCALE*SCALE)).h;
 I eps=two*p[N]/(one+sq(p[N]));
 double rim=(f/rt(two)*sq(eps)*(one+num(N)/num(63))).h;
 double base=(num(4)*rt(pi)*(one+sq(pi)/num(6))).h;
 std::vector<std::pair<double,int>> top;
 for(unsigned ii=0;ii<block.size();ii++) top.push_back({block[ii],ii});
 std::sort(top.rbegin(),top.rend());
 for(int ii=0;ii<24;ii++){
    const auto [z,ind]=top[ii];int i=ind/NA/NR,j=(ind/NA)%NR,k=ind%NA;
    std::printf("BLOCK i=%d..%d j=%d..%d k=%d..%d upper=%.17g\n",i*RB,std::min(N,(i+1)*RB)-1,j*RB,std::min(N,(j+1)*RB)-1,k*AB,(k+1)*AB-1,(num(128)*rt(pi)*lip*num(z)/num((double)SCALE*SCALE)).h);
 }
 const double prefmain=(num(128)*rt(pi)*lip*num(total0)/num((double)SCALE*SCALE)).h;
 std::printf("mode0 main only %.17g\n",prefmain);
 return 0;
}
