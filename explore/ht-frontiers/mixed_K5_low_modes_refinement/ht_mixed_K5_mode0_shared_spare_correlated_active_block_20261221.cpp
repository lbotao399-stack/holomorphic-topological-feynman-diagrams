#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>
#include <array>
#include <list>
#include <memory>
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




constexpr int G=8192,FINE=1024;
I one=num(1),two=num(2),half=num(.5),pi={3.141592653589793,3.141592653589794};
I ipow(I x,int n){I a=one;while(n-- > 0)a=a*x;return a;}
I pow8(I x,int n){return ipow(x,n/8)*ipow(rt(rt(rt(x))),n%8);}
I in01(I x){return {std::max(0.,x.l),std::min(1.,x.h)};}
I hull(I a,I b){return {std::min(a.l,b.l),std::max(a.h,b.h)};}
I ratio(int a,int b){return num(a)/num(b);}
I ch(I q){return (q+inv(q))*half;} I sh(I q){return (inv(q)-q)*half;}
I interval(I a,I b){return {a.l,b.h};}
std::array<I,G+1> cs,sn;
int mod(int i){i%=G;return i<0?i+G:i;}
int floorDiv(int i,int d){int q=i/d;return i<0&&i%d?q-1:q;}
I cosRange(int a,int b){
 I v=hull(cs[mod(a)],cs[mod(b)]);
 int lo=-floorDiv(-a,G/2),hi=floorDiv(b,G/2);
 for(int j=lo;j<=hi;j++)if(j%2)v.l=-1;else v.h=1;
 return {std::max(-1.,v.l),std::min(1.,v.h)};
}
struct R{I q,c,s,dw,wm,sm,dl,dh;};
R radial(I QL,I QH){
 I q=interval(QL,QH),dl=ch(QH),dh=ch(QL),wm=(dl+dh)*half;
 return {q,{dl.l,dh.h},{sh(QH).l,sh(QL).h},dh-dl,wm,rt(sq(wm)-one),dl,dh};
}
struct A{int lo,hi; I c,s;};
A angle(int lo,int hi){return {lo,hi,cosRange(lo,hi),cosRange(lo-G/4,hi-G/4)};}
double mass(R r,A a,const int pw[3]){
 I C[3]={a.c,num(0)-a.c,a.s},D[3]={num(0)-a.s,a.s,a.c};
 I f=two/pi;
 for(int i=0;i<3;i++){I den=r.c-r.s*C[i];den.l=std::max(den.l,r.q.l);f=f*pow8(inv(two*den),pw[i]);}
 I dw=r.dw,dt=two*pi*num(a.hi-a.lo)/num(G);
 if(r.s.l<=0)return (f*dw*dt).h;
 I g=two/pi,sw=inv(sq(r.s)*r.s),sp=r.c/r.s;
 I mmC=num(0),mmS=num(0);
 if((a.lo+a.hi)%2==0){int j=mod((a.lo+a.hi)/2);mmC=cs[j];mmS=sn[j];}
 else {
   I den=two*rt((one+cs[mod(a.hi-a.lo)])*half);
   mmC=(cs[mod(a.lo)]+cs[mod(a.hi)])/den;
   mmS=(sn[mod(a.lo)]+sn[mod(a.hi)])/den;
 }
 I MC[3]={mmC,num(0)-mmC,mmS};
 I x=num(0),xx=num(0),y=num(0),yy=num(0);
 for(int i=0;i<3;i++){
   I d0=r.wm-r.sm*MC[i];d0.l=std::max(d0.l,r.q.l);g=g*pow8(inv(two*d0),pw[i]);
   I P=ratio(pw[i],8),den=r.c-r.s*C[i];den.l=std::max(den.l,r.q.l);I iv=inv(den);
   I X=(one-sp*C[i])*iv,Y=(num(0)-r.s*D[i])*iv;
   x=x-P*X;y=y-P*Y;xx=xx+P*(sq(X)-sw*C[i]*iv);yy=yy+P*(sq(Y)-r.s*C[i]*iv);
 }
 auto absU=[](I k){return std::max(std::abs(k.l),std::abs(k.h));};
 I err=(sq(dw)*num(absU(f*(xx+sq(x))))+sq(dt)*num(absU(f*(yy+sq(y)))))/num(24);
 return ((num(std::min(f.h,(g+err).h)))*dw*dt).h;
}
I ePair(R x,R y,int a,int b){
 I q=x.q/y.q; double near=q.l<=1&&q.h>=1?1.:(q.h<1?q.h:q.l);
 I f=num(near),u=num(q.l),v=num(q.h);
 I mi=(f+inv(f))*half,l=(u+inv(u))*half,r=(v+inv(v))*half;
 I hh=I{std::max(1.,mi.l),std::max(l.h,r.h)}+x.s*y.s*(one-cosRange(a,b));
 hh.l=std::max(1.,hh.l);
 return in01(inv(hh+rt(sq(hh)-one)));
}
double Jup(double tx,I x,I y){
 // Jointly optimize the real elliptic moduli, preserving n=tXY and m=Y^2.
 const double q=std::min(y.h,std::min(1.,U(tx*x.h)));
 const double yy=std::max(y.l,q);
 const I N=in01(num(q)*num(yy)),z=sq(num(yy)),z2=sq(z),z3=z2*z,z4=sq(z2);
 I J=(pi*half)/(one+rt(one-N)),a=pi/num(4),c=a/sq(one+rt(one-N));
 I p0=one-z/num(8)-z2/num(64)-num(5)*z3/num(1024)-num(35)*z4/num(16384);
 I p1=one-z/num(4)-num(5)*z2/num(128)-num(7)*z3/num(512)-num(105)*z4/num(16384);
 return std::min({1.,J.h,(a*p0+N*c*p1).h});
}
struct F{I p,v,r;};
F ferm(R x,A a){
 I u=x.s*a.s, k=rt(one+sq(u)),V=u.h<=0?inv(k-u):k+u;
 V.l=std::max(V.l,(inv(k+num(std::max(std::abs(u.l),std::abs(u.h))))).l);
 I pd=x.c+x.s*a.c,pn=x.c-x.s*a.c;
 pd.l=std::max(pd.l,x.q.l);pn.l=std::max(pn.l,x.q.l);
 return {rt(pn/pd),V,inv(k)};
}
int main(int argc,char**argv){
 if(argc<8||(argc-5)%3!=0)throw std::runtime_error("K M UV US followed by i j direct_k triples");
 const int K=atoi(argv[1]),M=atoi(argv[2]),radD=atoi(argv[3]),UD=atoi(argv[4]);
 if(K<1||K>16||16%K||M<16||M>256||(M&(M-1))||radD<8||radD>128||UD<8||UD>128)
   throw std::runtime_error("batch cap");
 struct Block{int i,j,k;double direct=0,tail=0,holder=0;};
 std::vector<Block> bs;
 for(int a=5;a<argc;a+=3){
   int i=atoi(argv[a]),j=atoi(argv[a+1]),k=mod(atoi(argv[a+2])*8)/8;
   if(i<0||j<0||i+16>352||j+16>352||i%16||j%16)throw std::runtime_error("unaligned kept macrocell");
   for(const auto &v:bs)if(i==v.i&&j==v.j)for(int p=0;p<32;p++)for(int q=0;q<32;q++)
       if((k+p)%FINE==(v.k+q)%FINE)throw std::runtime_error("overlapping signed offsets");
   bs.push_back({i,j,k});
 }
 I cw=num(0);for(int i=4;i<G;i*=2)cw=rt((one+cw)*half);
 I sw=rt(one-sq(cw));cs[0]=one;sn[0]=num(0);
 for(int j=0;j<G;j++){
   cs[j+1]=cs[j]*cw-sn[j]*sw;sn[j+1]=sn[j]*cw+cs[j]*sw;
   if(j+1==G/4){cs[j+1]=num(0);sn[j+1]=one;}
   if(j+1==G/2){cs[j+1]=num(-1);sn[j+1]=num(0);}
   if(j+1==3*G/4){cs[j+1]=num(0);sn[j+1]=num(-1);}
   if(j+1==G){cs[j+1]=one;sn[j+1]=num(0);}
 }
 const int pb[3]={9,9,8};
 std::vector<I> q(353);q[0]=one;for(int i=1;i<=352;i++)q[i]=q[i-1]*ratio(63,64);
 int UV=radD,US=UD;
 if(UV<8||UV>128||US<8||US>128||G%(4*UV)||G%(4*US))throw std::runtime_error("UV/US grid must divide quarter circle");
 struct FU{F f;double mass;int str;};
 std::vector<FU> spare;
 auto fermiAngles=[&](int bins){
   std::vector<std::pair<int,int>> out;int e=G/4,dl=e/bins;
   for(int j=0;j+1<bins;j++)out.push_back({j*dl,(j+1)*dl});
   for(int z=dl;z>1;z/=2)out.push_back({e-z,e-z/2});
   return out;
 };
 auto th=fermiAngles(UV),ps=fermiAngles(US);
 for(auto [ta,tb]:th){
   const I R=interval(cs[tb],cs[ta]),t=interval(sn[ta],sn[tb]);
   const I v=(one+t)/R;
   for(auto [pa,pb]:ps){
     const double wt=(two*pi*num((tb-ta)*(pb-pa))*rt(num(R.h))/(num(G)*num(G)*rt(two))).h;
     I a=interval(sn[pa],sn[pb]),b=interval(cs[pb],cs[pa]);
     I U0=R*a/b,k=rt(one+sq(U0)),p=k+U0;
     I z=in01(t/k);
     const double wp=(num(wt)*half*(one+num(z.h))).h;
     const double wm=(num(wt)*half*(one-num(z.l))).h;
     const int lhs=pa<G/8?0:1;
     spare.push_back({{p,v,R},wp,lhs});spare.push_back({{inv(p),v,R},wp,2});
     spare.push_back({{p,inv(v),R},wm,lhs});spare.push_back({{inv(p),inv(v),R},wm,2});
   }
 }
 const I dth=two*pi/num(G);
 const double spareTail=(dth*rt(dth)/(num(3)*rt(two))+num(.425)*num(4)/num(G)).h;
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

 auto maxGap=[](I a,I b){
     double q=std::max({1.,U(a.h/b.l),U(b.h/a.l)}),d=U(q-1);
     return U(U(d*d)/D(2*q));
 };
 const int g=G/M,l=G/FINE,step=16/K; const size_t ns=spare.size();
 const double A0=(pi/num(4)).h,discount=U(1.+(ns+8)*0x1p-49);
 struct View{
   R r;std::array<double,FINE> mass;std::vector<double> X,Y,Xu,Yu,Ym; std::vector<I> Rm;
   std::vector<std::array<double,3>> AX,AY;
 };
 std::list<std::pair<int,std::shared_ptr<View>>> cache;
 const size_t cap=std::max(size_t(2),std::min(size_t(8),size_t(180000000)/(2*M*ns*sizeof(double))));
 size_t hit=0,miss=0,dots=0,raw=0;
 auto get=[&](int i){
   for(auto it=cache.begin();it!=cache.end();it++)if(it->first==i){
      auto v=it->second;cache.splice(cache.begin(),cache,it);hit++;return v;
   }
   miss++;
   auto v=std::make_shared<View>();
   v->r=radial(q[i+step],q[i]);
   for(int a=0;a<FINE;a++)v->mass[a]=mass(v->r,angle(a*l,(a+1)*l),pb);
   v->X.resize(M*ns);v->Y.resize(M*ns);v->Xu.resize(M*ns);v->Yu.resize(M*ns);v->Ym.resize(M*ns);v->Rm.resize(M);v->AX.resize(M);v->AY.resize(M);
   for(int a=0;a<M;a++){
     const F z=ferm(v->r,angle(a*g,(a+1)*g));v->Rm[a]=z.r;
     for(size_t h=0;h<ns;h++){
       const auto &sp=spare[h];const F&u=sp.f;
       const double A=std::max(1.,D(1/U(z.r.h*u.r.h))),B=std::max(1.,D(1+gap(z.v,u.v)));
       const double f=coupled(A,B,D(u.p.l/z.p.h),U(u.p.h/z.p.l));
       const double fx=std::min(1.,U(f*rt(rt(num(U(u.r.h/z.r.l)))).h));
       const double fy=std::min(1.,U(U(std::sqrt(f))*rt(rt(num(U(z.r.h/u.r.l)))).h));
       const double Hhi=U(U(1+maxGap(z.v,u.v))+U(maxGap(z.p,u.p)/D(z.r.l*u.r.l)));
       const double elo=D(1/U(Hhi+U(std::sqrt(std::max(0.,U(U(Hhi*Hhi)-1))))));
       const I m=num(std::max(0.,D(elo*elo))),m2=sq(m);
       const I p0=one-m/num(8)-m2/num(64)-num(5)*m2*m/num(1024)-num(35)*sq(m2)/num(16384);
       const double y0=(num(fy)*pi*p0/num(4)).h,wy=U(y0*sp.mass);
       const double Hlo=std::max(1.,D(B+D(A*gap(z.p,u.p))));
       const double Yhi=std::min(1.,(inv(num(Hlo)+rt(sq(num(Hlo))-one))).h);
       const I mh=sq(num(Yhi)), mh2=sq(mh);
       const I pH=one-mh/num(8)-mh2/num(64)-num(5)*mh2*mh/num(1024)-num(35)*sq(mh2)/num(16384);
       const I qhi=num(u.p.h)/num(z.p.l);
       v->Xu[a*ns+h]=f;
       v->Yu[a*ns+h]=(rt(num(f))*pi*p0*num(sp.mass)/num(4)).h;
       v->Ym[a*ns+h]=(rt(num(qhi.h)*num(Yhi))*pi*pH*num(sp.mass)/num(4)).h;
       for(double a:{fx,wy})if(a!=0&&(!(a>=1e-90)||a>1e20))throw std::runtime_error("normal positive dot envelope");
       v->X[a*ns+h]=fx;v->Y[a*ns+h]=wy;
       v->AX[a][sp.str]=U(v->AX[a][sp.str]+U(U(fx*U(std::sqrt(fx)))*sp.mass));
       v->AY[a][sp.str]=U(v->AY[a][sp.str]+U(U(U(y0*y0)*y0)*sp.mass));
     }
   }
   cache.push_front({i,v});if(cache.size()>cap)cache.pop_back();
   return v;
 };
 auto cbrtU=[](double a){
   if(a==0)return 0.;
   double b=U(std::cbrt(a));while(D(D(b*b)*b)<a)b=U(b);
   return b;
 };
 std::vector<unsigned char> done(bs.size(),0); double candidate=0.; if(bs.size()!=1)throw std::runtime_error("one matched comparison");
 for(size_t s0=0;s0<bs.size();s0++)if(!done[s0]){
   std::vector<int> bb;
   const int i0=bs[s0].i,j0=bs[s0].j;
   for(size_t j=0;j<bs.size();j++)if(bs[j].i==i0&&bs[j].j==j0){bb.push_back(j);done[j]=1;}
   for(int i=i0;i<i0+16;i+=step)for(int j=j0;j<j0+16;j+=step){
     auto x=get(i),y=get(j);
     std::vector<std::vector<double>> WW(bb.size(),std::vector<double>(M*M));
     std::vector<unsigned char> active(M*M);
     for(size_t m=0;m<bb.size();m++){
       int k0=bs[bb[m]].k;
       for(int k=k0;k<k0+32;k++){
         const double e=ePair(x->r,y->r,(k-1)*l,(k+1)*l).h;
         for(int a=0;a<FINE;a++){
           int b=(a+k)%FINE,jg=a/(FINE/M),kg=b/(FINE/M),q=jg*M+kg;
           WW[m][q]=U(WW[m][q]+U(U(x->mass[a]*y->mass[b])*e));
           if(WW[m][q]>0.){active[q]=1;}
         }
       }
       for(double a:WW[m])if(a>0.)raw++;
     }
     for(int a=0;a<M;a++)for(int b=0;b<M;b++){
       const int h=a*M+b;if(!active[h])continue;
       dots++;
       double dot=0,holder=0,matched=0;
       // Vectorization may use fused multiply-add, but no signed terms.
       const double* xx=x->X.data()+a*ns;const double *yy=y->Y.data()+b*ns;
       for(size_t q=0;q<ns;q++)dot+=xx[q]*yy[q];
       const double rr=rt(rt(num(y->Rm[b].h)/num(x->Rm[a].l))).h;
       for(size_t q=0;q<ns;q++){
         const double z0=U(xx[q]*yy[q]);
         const double z1=U(U(x->Xu[a*ns+q]*std::min(y->Yu[b*ns+q],y->Ym[b*ns+q]))*rr);
         const double matchedTerm=std::min(z0,z1);
         if(matchedTerm!=0.&&(!(matchedTerm>=1e-180)||matchedTerm>1e40))
           throw std::runtime_error("matched positive dot envelope");
         matched+=matchedTerm;
       }
       matched=U(matched*discount);
       if(!(dot>=0&&std::isfinite(dot)))throw std::runtime_error("nonfinite dot");
       dot=U(dot*discount);
       for(int q=0;q<3;q++){
          const double u=cbrtU(x->AX[a][q]),v=cbrtU(y->AY[b][q]);
          holder=U(holder+U(U(u*u)*v));
       }
       for(size_t j=0;j<bb.size();j++)if(WW[j][h]>0.){
          auto &B=bs[bb[j]];const double w=WW[j][h];
          B.direct=U(B.direct+U(w*dot));B.holder=U(B.holder+U(w*holder));B.tail=U(B.tail+w);candidate=U(candidate+U(w*matched));
       }
     }
   }
 }
 const I pref=num(128)*rt(pi);
 double total=0;
 for(const auto &B:bs){
   const double D0=(pref*num(B.direct)).h,H0=(pref*num(B.holder)).h;
   const double tail=(pref*num(B.tail)*num(spareTail)*num(A0)).h;
   total=U(total+U(D0+tail));double candidateInt=(pref*num(candidate)).h;printf("matched candidate interior=%.17g tail=%.17g total=%.17g\n",candidateInt,tail,U(candidateInt+tail));
   printf("mode0 block i=%d j=%d direct-k=%d interior=%.17g tail=%.17g total=%.17g same-grid Holder=%.17g\n",B.i,B.j,(B.k>=FINE/2?B.k-FINE:B.k),D0,tail,U(D0+tail),U(H0+tail));
 }
 printf("mode0 aggregate upper %.17g cache %zu hits %zu misses cap %zu, shared dots %zu separate dots %zu\n",total,hit,miss,cap,dots,raw);
}
