#include <gmpxx.h>
#include <array>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
Z floor_root(const Z& n){Z out;mpz_sqrt(out.get_mpz_t(),n.get_mpz_t());return out;}
const Z S=Z(1)<<96;
void need(bool b,const char* m){if(!b)throw std::runtime_error(m);}
Z quo(const Z& a,const Z& b){need(b>0,"denominator"); Z q=a/b,r=a%b; if(r<0)--q; return q;}
Z up(const Z& a,const Z& b){return -quo(-a,b);}
Z zp(Z x,int n){Z y=1; for(;n;n>>=1,x*=x)if(n&1)y*=x;return y;}
struct I{Z l,h;};
I rat(const Z& a,const Z& b=1){return {quo(a*S,b),up(a*S,b)};}
I add(const I&a,const I&b){return {a.l+b.l,a.h+b.h};}
I neg(const I&a){return {-a.h,-a.l};}
I sub(const I&a,const I&b){return add(a,neg(b));}
I mul(const I&a,const I&b){
 if(a.l>=0&&b.l>=0)return {quo(a.l*b.l,S),up(a.h*b.h,S)};
 Z p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,t=a.h*b.h;
 return {quo(std::min(std::min(p,q),std::min(r,t)),S),up(std::max(std::max(p,q),std::max(r,t)),S)};
}
I sq(const I&a){Z l=a.l*a.l,h=a.h*a.h; return {(a.l<=0&&a.h>=0)?Z(0):quo(std::min(l,h),S),up(std::max(l,h),S)};}
I rec(const I&a){need(a.l>0,"positive reciprocal");return {quo(S*S,a.h),up(S*S,a.l)};}
I half(const I&a){return {quo(a.l,2),up(a.h,2)};}
I root(const I&a){
 need(a.l>=0,"real sqrt");
 Z p=a.l*S,q=a.h*S;
 Z x=floor_root(p),y=floor_root(q);
 if(y*y<q)++y;
 return {x,y};
}
bool encl(const I&a,const Z& x){return a.l<=x*S&&x*S<=a.h;}
struct C{I x,y;};
C cm(const C&a,const C&b){return {sub(mul(a.x,b.x),mul(a.y,b.y)),add(mul(a.x,b.y),mul(a.y,b.x))};}
C cs(const C&a,const C&b){return {sub(a.x,b.x),sub(a.y,b.y)};}
C ca(const C&a,const C&b){return {add(a.x,b.x),add(a.y,b.y)};}
I norm(const C&a){return add(sq(a.x),sq(a.y));}
C scale(const C&a,const I&b){return {mul(a.x,b),mul(a.y,b)};}
C turn(C a){return {neg(a.y),a.x};}
std::vector<C> circle(int N){
 need(N==160||N==256||N==384||N==512||N==768||N==1024||N==1152||N==1536,"fixed order");
 const C id{rat(1),rat(0)};
 const int start=N==1152?9:(N==384||N==768||N==1536)?6:N==160?5:4; I r5=mul(rat(1,4),sub(root(rat(5)),rat(1))); C v=(N==384||N==768||N==1536)?C{rat(1,2),half(root(rat(3)))}:N==160?C{r5,root(sub(rat(1),sq(r5)))}:C{rat(0),rat(1)};
 if(N==1152){
   Z a=rat(3,4).l,b=rat(4,5).h;
   auto poly=[](const Z&m)->Z{return 8*m*m*m-6*m*S*S+S*S*S;};
   need(poly(a)<0&&poly(b)>0,"cos(2pi/9) bracket");
   while(b-a>1){Z m=(a+b)/2; if(poly(m)<0)a=m;else b=m;}
   I c{a,b};v={c,root(sub(rat(1),sq(c)))};
 }
 int q=N/start;need(N%start==0&&q>0&&(q&(q-1))==0,"dyadic root tower");
 for(int n=start;n<N;n*=2)v={root(half(add(rat(1),v.x))),root(half(sub(rat(1),v.x)))};
 std::vector<C> dest(N); C cur=id;
 for(int j=0;j<N/4;j++){
   C t=cur;
   for(int k=0;k<4;k++){dest[j+(N/4)*k]=t;t=turn(t);}
   cur=cm(cur,v);
 }
 need(encl(cur.x,0)&&encl(cur.y,1),"root encloses i");
 C sum{rat(0),rat(0)};
 for(int j=0;j<N;j++)sum=ca(sum,dest[j]);
 need(encl(sum.x,0)&&encl(sum.y,0),"linear mode");
 for(int j:{0,N/4,N/2,3*N/4})need(encl(norm(dest[j]),1),"anchor norm");
 return dest;
}
struct Row{int weight; std::array<int,3> p0,p3;};
std::array<std::array<Row,6>,3> rows(){
 std::array<std::array<Row,6>,3> result;
 for(int i=0;i<3;i++){
   int j=(i==0?1:0),k=3-i-j,r=0;
   auto save=[&](int w,std::array<int,3> l){
     need(l[0]+l[1]+l[2]==0,"tilts"); Row row;
     row.weight=w;int total=0;
     for(int v=0;v<3;v++){
       int d=(v==i?4:5);
       row.p0[v]=d-l[v];row.p3[v]=d+l[v];
       need(row.p0[v]>=2&&row.p0[v]<=8&&row.p3[v]>=2&&row.p3[v]<=8,"powers");
       need(row.p0[v]%2==0&&row.p3[v]%2==0,"half-integer powers only");
       total+=row.p0[v]+row.p3[v]+4;
     }
     need(total==40,"total exponent");
     result[i][r++]=row;
   };
   for(int x:{-1,1})for(int y:{-1,1}){
     std::array<int,3> l{};l[i]=2*x;l[j]=-x+2*y;l[k]=-x-2*y;save(1,l);
   }
   for(int z:{-1,1}){std::array<int,3> l{};l[j]=3*z;l[k]=-3*z;save(-2,l);}
 }
 return result;
}
struct Prep{C aw,den,num;I n;};
Prep make(const C&a,const C&w,const I& t){
 C d{rat(1),rat(0)},b{t,rat(0)},aw=cm(a,w);
 return {aw,ca(d,scale(aw,t)),ca(aw,b),mul(half(sub(rat(1),sq(t))),sub(rat(1),norm(a)))};
}
std::array<I,3> poisson(const Prep& a,const C&z){
 C u=cm(z,a.num);
 // Ordered anchors (-1,+1,+i); the last conjugate multiplier is -i.
 return {mul(a.n,rec(norm(ca(a.den,u)))),
         mul(a.n,rec(norm(cs(a.den,u)))),
         mul(a.n,rec(norm(ca(a.den,turn(u)))))};
}
I alias(){
 Z z32=zp(32,1536),w4=zp(4,256);
 I z=rat(1419*zp(27782698107168L,10)*zp(64,10)*z32,256*zp(5508587526917L,10)*zp(61,10)*(zp(33,1536)-z32));
 I w=rat(1419*zp(996,10)*zp(40,10)*w4,256*zp(245,10)*zp(11,10)*(zp(5,256)-w4));
 I a=add(z,w);
 need(a.l>=0&&a.h<rat(1,zp(10,10)).l,"tenth band alias below 1e-10");
 return a;
}
I band(const char*l,const char*h){Z q=zp(10,22);return {rat(Z(l),q).l,rat(Z(h),q).h};}
void out(const char* name,const I&a){std::cout<<name<<" ["<<a.l<<","<<a.h<<"] / "<<S<<"\n";}
int main(int argc,char**argv){try{
 bool smoke=argc==2&&std::string(argv[1])=="--smoke";
 need(smoke||argc==1,"only --smoke or no arguments");
 const C a[3]={{rat(-201,25857),rat(19392,25857)},
               {rat(0),rat(-3,4)},
               {rat(201,25857),rat(19392,25857)}};
 for(const auto& j:a)need(norm(j).h<sq(rat(751,1000)).l,"template radius");
 const I outer=band("4374600850372770192565","4374600850372770192566");
 const I inner=band("477341774122845416127","477341774122846074158");
 const I beta[3]={outer,inner,outer}; I phase=rat(1);
 for(int i=0;i<3;i++){
   int j=(i==0?1:0),k=3-i-j;
   I CD=add(rat(1),mul(mul(rat(2),norm(cs(a[j],a[k]))),
             rec(mul(sub(rat(1),norm(a[j])),sub(rat(1),norm(a[k]))))));
   need(CD.l>S,"true side");
   I z=rec(add(CD,root(sub(sq(CD),rat(1)))));
   phase=mul(phase,sq(z));need(beta[i].l>0&&beta[i].h<S,"beta bands");
 }
 need(phase.l>0&&phase.h<S,"strict common phase");
 auto qz=circle(1536),qw=circle(256),q160=circle(160);
 auto rr=rows(); I error=alias(), rem=rat(2,zp(10,9));
 need(15*zp(10,18)*zp(3,40)<2*(zp(3,80)-1),"ellipse interpolation remainder below 2e-9");
 need(6*zp(7,10)*zp(5,20)<3*zp(10,9)*zp(6,10)*zp(2,20),"complex row cap below 3e9");
 std::array<I,40> nodes,fval,coef;
 for(int j=0;j<40;j++){
   I s=mul(rat(3874204890L,25937424601L),add(rat(1),mul(rat(1,10),q160[2*j+1].x)));
   I tau=mul(sub(rat(1),s),rec(add(rat(1),s)));
   need(tau.l>=rat(985263601,1372684090).h&&tau.h<=rat(11225320100L,14712104501L).l,"real tau band");
   nodes[j]=tau;
   for(const auto& t:a){
     auto value=poisson(make(t,qw[0],tau),qz[0]);
     for(const auto& v:value)need(v.l>0&&v.h<27*S,"Poisson smoke");
   }
 }
 out("uniform alias",error);out("true phase",phase);
 if(smoke){std::cout<<"SMOKE PASS, no signed samples\n";return 0;}
 for(int nn=0;nn<40;nn++){
 I tau=nodes[nn];
 I sum=rat(0);
 unsigned int count_weight=0,count_fixed=0;
 for(int iw=0;iw<256;iw++){
   const int jw=(128-iw+256)%256;
   if(iw>jw)continue;
   const C& w=qw[iw];
   Prep p[3]={make(a[0],w,tau),make(a[1],w,tau),make(a[2],w,tau)};
   for(int iz=0;iz<1536;iz++){
     const int jz=(768-iz+1536)%1536;
     if(iw==jw&&iz>jz)continue;
     const bool fixed=iw==jw&&iz==jz;
     count_fixed+=fixed;
     count_weight+=fixed?1:2;
     const C& z=qz[iz];
     std::array<std::array<I,9>,3> two[2]; I shared=rat(1);
     for(int j=0;j<3;j++){
       auto b=poisson(p[j],z);
       for(const auto& x:b)need(x.l>0&&x.h<27*S,"real Poisson guard");
       shared=mul(shared,b[2]);
       for(int k=0;k<2;k++){
         auto& v=two[k][j];
         v[2]=root(b[k]);v[4]=b[k];v[6]=mul(v[4],v[2]);v[8]=sq(v[4]);
       }
     }
     I s=rat(0);
     for(int i=0;i<3;i++){
       I ms=rat(0);
       for(const auto& row:rr[i]){
         I term=rat(1);
         for(int j=0;j<3;j++)term=mul(term,mul(two[0][j][row.p0[j]],two[1][j][row.p3[j]]));
         ms=add(ms,row.weight==1?term:neg(add(term,term)));
       }
       s=add(s,mul(beta[i],ms));
     }
     s=mul(s,shared);sum=add(sum,fixed?s:add(s,s));
   }
 }
 need(count_fixed==4&&count_weight==1536*256,"exact reflection orbit count");
 Z count=Z(4)*1536*256;
 I sample{quo(sum.l,count),up(sum.h,count)};
 fval[nn]={sample.l-error.h,sample.h+error.h};
 std::cout<<"node "<<nn<<" ";out("aliased prephase",fval[nn]);std::cout.flush();
 }
 for(int k=0;k<40;k++){
  I sum=rat(0);
  for(int j=0;j<40;j++)sum=add(sum,mul(fval[j],q160[(k*(2*j+1))%160].x));
  Z div=k==0?40:20;coef[k]={quo(sum.l,div),up(sum.h,div)};
 }
 I hull{0,0};
 for(int i=0;i<256;i++){
   I m=rat(2*i-255,256);
   std::array<I,40> T;T[0]=rat(1);T[1]=m;
   for(int k=2;k<40;k++) T[k]=sub(mul(add(m,m),T[k-1]),T[k-2]);
   I val=rat(0);
   for(int k=0;k<40;k++){
      I rad=rat(k*k,256);
      Z lo=T[k].l-rad.h,hi=T[k].h+rad.h,negS=-S;
      I panel{lo>negS?lo:negS,hi<S?hi:S};need(panel.l<=panel.h,"panel bound");
      val=add(val,mul(coef[k],panel));
   }
   val.l-=rem.h; val.h+=rem.h;
   if(i==0)hull=val;else {if(hull.l>val.l)hull.l=val.l;if(hull.h<val.h)hull.h=val.h;}
 }
 out("entire band certified prephase",hull);out("entire band certified phase included",mul(hull,phase));
 std::cout<<(hull.h<0?"STRICT NEGATIVE":hull.l>0?"STRICT POSITIVE":"UNRESOLVED")<<"\n";
 return(hull.h<0||hull.l>0)?0:3;
 }catch(const std::exception&e){std::cerr<<"GUARD: "<<e.what()<<"\n";return 2;}
}
