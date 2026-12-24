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
std::vector<C> circle(){
 const C id{rat(1),rat(0)}; C v{rat(0),rat(1)};
 for(int n=4;n<1024;n*=2)v={root(half(add(rat(1),v.x))),root(half(sub(rat(1),v.x)))};
 std::vector<C> dest(1024); C q=id;
 for(int j=0;j<256;j++){
   C t=q;
   for(int k=0;k<4;k++){dest[j+256*k]=t;t=turn(t);}
   q=cm(q,v);
 }
 need(encl(q.x,0)&&encl(q.y,1),"root encloses i");
 for(int j:{0,256,512,768})need(encl(norm(dest[j]),1),"anchor norm");
 for(int step:{1,2}){
   C sum{rat(0),rat(0)};
   for(int j=0;j<1024;j+=step)sum=ca(sum,dest[j]);
   need(encl(sum.x,0)&&encl(sum.y,0),"linear mode");
   I one=mul(rat(1024/step),rat(1,1024/step)); need(encl(one,1),"constant mode");
 }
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
Prep make(const C&a,const C&w){
 I t=rat(1,2);C d{rat(1),rat(0)},b{t,rat(0)},aw=cm(a,w);
 return {aw,ca(d,scale(aw,t)),ca(aw,b),mul(rat(3,8),sub(rat(1),norm(a)))};
}
std::array<I,3> poisson(const Prep& a,const C&z){
 C u=cm(z,a.num);
 // Ordered anchors (-1,+1,+i); the last conjugate multiplier is -i.
 return {mul(a.n,rec(norm(ca(a.den,u)))),
         mul(a.n,rec(norm(cs(a.den,u)))),
         mul(a.n,rec(norm(ca(a.den,turn(u)))))};
}
I alias(){
 Z c=12*zp(11,10);
 I z=rat(c*zp(3,20)*zp(16,1024),zp(17,1024)-zp(16,1024));
 I w=rat(c*zp(5,20)*zp(8,512),zp(3,20)*(zp(9,512)-zp(8,512)));
 I t=add(z,w);
 need(t.l>=0&&t.h<rat(1,1000).l,"alias scale");return t;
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
 auto q=circle();auto rr=rows();I error=alias();
 for(const auto& t:a){
   auto value=poisson(make(t,q[0]),q[0]);
   for(const auto& b:value)need(b.l>0&&b.h<11*S,"Poisson smoke");
 }
 out("exact alias enclosure",error);out("true k1 phase",phase);
 if(smoke){std::cout<<"SMOKE PASS, no signed samples\n";return 0;}
 I sum=rat(0);
 for(int w=0;w<1024;w+=2){
   Prep p[3]={make(a[0],q[w]),make(a[1],q[w]),make(a[2],q[w])};
   for(const C& z:q){
     std::array<std::array<I,9>,3> two[2]; I shared=rat(1);
     for(int j=0;j<3;j++){
       auto b=poisson(p[j],z);
       for(const auto& x:b)need(x.l>0&&x.h<11*S,"real Poisson guard");
       shared=mul(shared,b[2]);
       for(int k=0;k<2;k++){
         I r=root(root(b[k]));auto& v=two[k][j];
         v[2]=root(b[k]);v[3]=mul(v[2],r);v[4]=b[k];
         v[5]=mul(v[4],r);v[6]=mul(v[4],v[2]);v[7]=mul(v[5],v[2]);v[8]=sq(v[4]);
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
     s=mul(s,shared);sum=add(sum,s);
   }
 }
 Z n=Z(4)*1024*512;
 I sample{quo(sum.l,n),up(sum.h,n)};
 I result{sample.l-error.h,sample.h+error.h};
 out("trapezoid prephase",sample);out("certified prephase",result);
 out("certified phase included",mul(result,phase));
 std::cout << (result.h<0?"STRICT NEGATIVE":result.l>0?"STRICT POSITIVE":"STRADDLE") << "\n";
 return (result.h<0||result.l>0)?0:3;
 }catch(const std::exception&e){std::cerr<<"GUARD: "<<e.what()<<"\n";return 2;}
}
