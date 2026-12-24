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
 need(N==128||N==256||N==768,"fixed order");
 const C id{rat(1),rat(0)};
 const int start=N==768?6:4; C v=N==768?C{rat(1,2),half(root(rat(3)))}:C{rat(0),rat(1)};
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
 Z z16=zp(16,768),w4=zp(4,256);
 I z=rat(75*zp(88,20)*z16,4*zp(31,20)*(zp(17,768)-z16));
 I w=rat(75*zp(996,20)*w4,4*zp(245,20)*(zp(5,256)-w4));
 I a=add(z,w);
 need(a.l>=0&&a.h<rat(1,zp(10,9)).l,"uniform alias below 1e-9");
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
 auto qz=circle(768),qw=circle(256),q128=circle(128);
 auto rr=rows(); I error=alias(), rem=rat(1,zp(10,15));
 need(2*Z(8)*zp(10,24)<3*zp(6,32),"interpolation remainder below 1e-15");
 std::array<I,32> nodes,fval,coef;
 for(int j=0;j<32;j++){
   I tau=add(rat(1,2),mul(rat(1,100),q128[2*j+1].x));
   need(tau.l>=rat(49,100).h&&tau.h<=rat(51,100).l,"real tau band");
   nodes[j]=tau;
   for(const auto& t:a){
     auto value=poisson(make(t,qw[0],tau),qz[0]);
     for(const auto& v:value)need(v.l>0&&v.h<12*S,"Poisson smoke");
   }
 }
 out("uniform alias",error);out("true phase",phase);
 if(smoke){std::cout<<"SMOKE PASS, no signed samples\n";return 0;}
 // These interval numerators come from a hash-pinned complete prefix.
 need(error.l==Z("10670476209596695043")&&error.h==Z("10670476209596695045"),"prefix alias");
 need(phase.l==Z("11921434861444788636713")&&phase.h==Z("11921434861444788636714"),"prefix phase");
 fval[0]=I{Z("-1464296175787402233006094"),Z("-1464274834834982998266751")};
 fval[1]=I{Z("-1464642924308185997700177"),Z("-1464621583355766762949665")};
 fval[2]=I{Z("-1465332901971632627238177"),Z("-1465311561019213392465436")};
 fval[3]=I{Z("-1466359112663021295049297"),Z("-1466337771710602060243481")};
 fval[4]=I{Z("-1467711167885492592090888"),Z("-1467689826933073357241471")};
 fval[5]=I{Z("-1469375411016408385989246"),Z("-1469354070063989151086122")};
 fval[6]=I{Z("-1471335078861155394773470"),Z("-1471313737908736159807052")};
 fval[7]=I{Z("-1473570497232268824813410"),Z("-1473549156279849589774721")};
 fval[8]=I{Z("-1476059306767562149768485"),Z("-1476037965815142914649243")};
 fval[9]=I{Z("-1478776714856795583026959"),Z("-1478755373904376347819659")};
 fval[10]=I{Z("-1481695769376206599095741"),Z("-1481674428423787363793727")};
 fval[11]=I{Z("-1484787649924720912962102"),Z("-1484766308972301677559625")};
 fval[12]=I{Z("-1488021972393160395923075"),Z("-1488000631440741160415354")};
 fval[13]=I{Z("-1491367102946095669994212"),Z("-1491345761993676434377478")};
 fval[14]=I{Z("-1494790477815795287881171"),Z("-1494769136863376052152703")};
 fval[15]=I{Z("-1498258925656799096686573"),Z("-1498237584704379860844725")};
 fval[16]=I{Z("-1501738989547935762227900"),Z("-1501717648595516526272114")};
 fval[17]=I{Z("-1505197246023196663668301"),Z("-1505175905070777427599118")};
 fval[18]=I{Z("-1508600618742222346781072"),Z("-1508579277789803110600123")};
 fval[19]=I{Z("-1511916684567773742096232"),Z("-1511895343615354505806227")};
 fval[20]=I{Z("-1515113969908591395075020"),Z("-1515092628956172158679716")};
 fval[21]=I{Z("-1518162235231373822568174"),Z("-1518140894278954586072348")};
 fval[22]=I{Z("-1521032745673683063970665"),Z("-1521011404721263827380061")};
 fval[23]=I{Z("-1523698525731620699382405"),Z("-1523677184779201462703680")};
 fval[24]=I{Z("-1526134596079667101916437"),Z("-1526113255127247865157102")};
 fval[25]=I{Z("-1528318190723302961179192"),Z("-1528296849770883724347533")};
 fval[26]=I{Z("-1530228952892843860579292"),Z("-1530207611940424623684293")};
 fval[27]=I{Z("-1531849108349858018333942"),Z("-1531827767397438781385200")};
 fval[28]=I{Z("-1533163615073712918245405"),Z("-1533142274121293681253034")};
 fval[29]=I{Z("-1534160288595496640765539"),Z("-1534138947643077403740072")};
 fval[30]=I{Z("-1534829902518577709321466"),Z("-1534808561566158472273756")};
 std::cout<<"reused verified node enclosures 0 through 30\n";
 for(int nn=31;nn<32;nn++){
 I tau=nodes[nn];
 I sum=rat(0);
 for(const C& w:qw){
   Prep p[3]={make(a[0],w,tau),make(a[1],w,tau),make(a[2],w,tau)};
   for(const C& z:qz){
     std::array<std::array<I,9>,3> two[2]; I shared=rat(1);
     for(int j=0;j<3;j++){
       auto b=poisson(p[j],z);
       for(const auto& x:b)need(x.l>0&&x.h<12*S,"real Poisson guard");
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
 Z count=Z(4)*768*256;
 I sample{quo(sum.l,count),up(sum.h,count)};
 fval[nn]={sample.l-error.h,sample.h+error.h};
 std::cout<<"node "<<nn<<" ";out("aliased prephase",fval[nn]);std::cout.flush();
 }
 for(int k=0;k<32;k++){
  I sum=rat(0);
  for(int j=0;j<32;j++)sum=add(sum,mul(fval[j],q128[(k*(2*j+1))%128].x));
  Z div=k==0?32:16;coef[k]={quo(sum.l,div),up(sum.h,div)};
 }
 I hull{0,0};
 for(int i=0;i<256;i++){
   I m=rat(2*i-255,256);
   std::array<I,32> T;T[0]=rat(1);T[1]=m;
   for(int k=2;k<32;k++) T[k]=sub(mul(add(m,m),T[k-1]),T[k-2]);
   I val=rat(0);
   for(int k=0;k<32;k++){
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
