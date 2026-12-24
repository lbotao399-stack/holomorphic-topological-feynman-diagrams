#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
constexpr double eps=0x1p-49,tiny=0x1p-1022;
double D(double x){return x-std::abs(x)*eps-tiny;}
double U(double x){return x+std::abs(x)*eps+tiny;}
struct I{double l,h;};
I q(double x){return{x,x};}
I operator+(I a,I b){return{D(a.l+b.l),U(a.h+b.h)};}
I operator-(I a,I b){return{D(a.l-b.h),U(a.h-b.l)};}
I operator*(I a,I b){
 double d[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
 return{D(*std::min_element(d,d+4)),U(*std::max_element(d,d+4))};}
I iv(I a){assert(a.l>0);return{D(1/a.h),U(1/a.l)};}
I operator/(I a,I b){return a*iv(b);}
I sq(I a){
 double x=a.l*a.l,y=a.h*a.h;
 return {a.l<=0&&a.h>=0?0.:std::max(0.,D(std::min(x,y))),U(std::max(x,y))};}
I rt(I a){assert(a.h>=0);return{a.l<=0?0.:std::max(0.,D(std::sqrt(a.l))),U(std::sqrt(a.h))};}
I absUp(I a){return q(std::max(std::abs(a.l),std::abs(a.h)));}
I positive(I a){assert(a.h>=0);return{std::max(0.,a.l),a.h};}
I one=q(1),pi={3.141592653589793,3.141592653589794};
I ipow(I a,int n){I b=one;for(int i=0;i<n;i++)b=b*a;return b;}
constexpr int Dm=8;
using Vec=std::array<I,Dm>;
using Mat=std::array<Vec,Dm>;
constexpr int e[Dm][3]={{0,0,0},{1,0,0},{0,1,0},{0,0,1},{2,0,0},{1,1,0},{0,2,0},{0,0,2}};
struct Box {I x,y,R;};
struct Site {Box b;Mat M;};
std::array<I,5> mon(double a,double b){
 std::array<I,5> p;
 for(int i=0;i<5;i++)p[i]=(ipow(q(b),i+1)-ipow(q(a),i+1))/q(i+1);
 return p;
}
Site moments(int j,int k,int n,int micro,int p,int g,const std::array<double,4>& b){
 double h=(b[1]-b[0])/n,w=(b[3]-b[2])/n,xl=b[0]+j*h,yl=b[2]+k*w,xstep=h/micro,ystep=w/micro;
 Site s;s.b.x={xl,xl+h};s.b.y={yl,yl+w};s.b.R=rt(one-sq(s.b.x)-sq(s.b.y));
 I rho=iv(rt(ipow(q(2),2+p+g)));
 for(auto &r:s.M)for(auto &v:r)v=q(0);
 for(int i=0;i<micro;i++)for(int t=0;t<micro;t++){
  I x={xl+i*xstep,xl+(i+1)*xstep},y={yl+t*ystep,yl+(t+1)*ystep};
  I R=rt(one-sq(x)-sq(y));assert(R.l>0);
  assert(x.l>=0||x.h<=0);assert(y.l>=0||y.h<=0);
  I den=rho/(rt(ipow(one+x,p)*ipow(one-x,g))*(one-y));
  I x0=q((x.l+x.h)*.5),y0=q((y.l+y.h)*.5),rr=one-sq(x)-sq(y),
      R0=rt(one-sq(x0)-sq(y0)), den0=rho/(rt(ipow(one+x0,p)*ipow(one-x0,g))*(one-y0));
  I ix=iv(one+x),jx=iv(one-x),iy=iv(one-y),ir=iv(rr);
  I gx=(q(g)*jx-q(p)*ix)*q(.5),gy=iy,
    hx=(q(g)*sq(jx)+q(p)*sq(ix))*q(.5),hy=sq(iy);
  auto X=mon(x.l,x.h),Y=mon(y.l,y.h);
  std::array<I,5> PX,PY,CX,CY;
  for(int k=0;k<5;k++){PX[k]=ipow(x,k);PY[k]=ipow(y,k);CX[k]=ipow(x0,k);CY[k]=ipow(y0,k);}
  std::array<std::array<std::array<I,5>,5>,5> J;
  I hx2=q(xstep*xstep)/q(24),hy2=q(ystep*ystep)/q(24),area=q(xstep)*q(ystep);
  for(int k=0;k<=4;k++){
    I t=q(k+2),w=den*ipow(R,k+2),w0=den0*ipow(R0,k+2);
    I dx=gx-t*x*ir,dy=gy-t*y*ir;
    I dxx=hx-t*ir-q(2)*t*sq(x*ir)+sq(dx),dyy=hy-t*ir-q(2)*t*sq(y*ir)+sq(dy);
    for(int a=0;a<=4-k;a++)for(int b=0;b<=4-k-a;b++){
      I ax=PX[a]*dxx,ay=PY[b]*dyy;
      if(a>=1)ax=ax+q(2*a)*PX[a-1]*dx;
      if(a>=2)ax=ax+q(a*(a-1))*PX[a-2];
      if(b>=1)ay=ay+q(2*b)*PY[b-1]*dy;
      if(b>=2)ay=ay+q(b*(b-1))*PY[b-2];
      I err=hx2*absUp(w*PY[b]*ax)+hy2*absUp(w*PX[a]*ay);
      I md=w0*CX[a]*CY[b], mid={D(md.l-err.h),U(md.h+err.h)};
      I direct=w*X[a]*Y[b];mid=mid*area;
      J[a][b][k]={std::max(direct.l,mid.l),std::min(direct.h,mid.h)};
      assert(J[a][b][k].l<=J[a][b][k].h);
    }
  }
  for(int u=0;u<Dm;u++)for(int v=0;v<Dm;v++)
   s.M[u][v]=s.M[u][v]+J[e[u][0]+e[v][0]][e[u][1]+e[v][1]][e[u][2]+e[v][2]];
 }
 return s;
}
struct Node{I l,w;};
std::vector<Node> nd;
I alias= q(4)/q(12*20*20*20*20*20-1),cm,cp;
void init(){
 I z=q(3)/q(11),zz=sq(z),t=z,h=q(0);
 for(int k=0;k<20;k++){h=h+t/q(2*k+1);t=t*zz;}
 h=(h+I{0.,(t/(q(41)*(one-zz))).h})*q(2);
 I qv=q(1.75),cc=q(2)*h/pi;
 for(int k=-40;k<=28;k++){
   I w=ipow(qv,std::abs(k)); if(k<0)w=iv(w);
   I l=iv(one+sq(w)); nd.push_back({l,cc*w*l});
 }
 cm=cc*iv(ipow(qv,40))/(qv-one);
 cp=cc*iv(ipow(qv,28))/(qv-one);
}
struct Eval {I val,da,dc;};
Eval oneNode(double a,double c,I l,bool grad){
 I A=positive(one-l+l*q(a)),C=positive(one-l+l*q(c));
 I u=rt(A),v=rt(C),z=u+v,V=q(2)/sq(z);
 if(!grad)return {V,q(0),q(0)};
 return {V,(q(0)-l*V)/(u*z),(q(0)-l*V)/(v*z)};
}
Eval eval(double a,double c,bool half,bool up,bool grad=false){
 if(!half)return oneNode(a,c,one,grad);
 Eval z{q(0),q(0),q(0)};
 for(auto n:nd){auto k=oneNode(a,c,n.l,grad);
  z.val=z.val+n.w*k.val; z.da=z.da+n.w*k.da; z.dc=z.dc+n.w*k.dc;
 }
 if(up){auto s=oneNode(a,c,one,grad);z.val=z.val+cm*s.val+cp*q(.5);
        z.da=z.da+cm*s.da;z.dc=z.dc+cm*s.dc;}
 I div=up?one-alias:one+alias;
 return {z.val/div,z.da/div,z.dc/div};
}
Vec coef(I p,I x,I y,I z){
 I a=p+(x+y)*q(.5)+z*q(.25), b=(q(0)-x-y-z)*q(.5), c=(y-x)*q(.5),d=z*q(.25);
 return {a,b,b,c,d,q(2)*d,d,q(0)-d};
}
std::array<I,2> box(const Site &A,const Site &C){
 I d=sq(A.b.x-C.b.x)+sq(A.b.y-C.b.y);
 I a=q(.25)*(d+sq(A.b.R-C.b.R));
 I c=q(.25)*(d+sq(A.b.R+C.b.R));
 a={std::max(0.,a.l),std::min(1.,a.h)};
 c={std::max(0.,c.l),std::min(1.,c.h)};
 return {a,c};
}
struct P{Vec lo,hi;double l2,sec2,loavg,hiavg;};
P makeP(const Site&A,const Site&C,bool half){
 auto r=box(A,C); I a=r[0],c=r[1]; assert(a.l<a.h&&c.l<c.h&&c.l>0.);
 I p00=q(eval(a.l,c.l,half,true).val.h),p01=q(eval(a.l,c.h,half,true).val.h),
   p10=q(eval(a.h,c.l,half,true).val.h),p11=q(eval(a.h,c.h,half,true).val.h);
 I ha=q(a.h)-q(a.l),hc=q(c.h)-q(c.l);
 I xy=(p11-p10-p01+p00)/(ha*hc);
 I x=(p10-p00)/ha-xy*q(c.l),y=(p01-p00)/hc-xy*q(a.l);
 Vec Hi=coef(p00-x*q(a.l)-y*q(c.l)-xy*q(a.l)*q(c.l),x,y,xy);
 Vec Lo=coef(q(std::max(0.,eval(a.h,c.h,half,false).val.l)),q(0),q(0),q(0));
 if(a.l>0.){
    double ac=(a.h+a.l)*.5,cc=(c.h+c.l)*.5;assert(ac>=a.l&&ac<=a.h&&cc>=c.l&&cc<=c.h);
    Eval E=eval(ac,cc,half,false,true);
    double dx=(E.da.l+E.da.h)*.5,dy=(E.dc.l+E.dc.h)*.5;
    I er=absUp(E.da-q(dx))*absUp(a-q(ac))+absUp(E.dc-q(dy))*absUp(c-q(cc));
    double z=(q(E.val.l)-er).l;
    I cen=q(z)-q(dx)*q(ac)-q(dy)*q(cc);
    I test=cen+q(dx)*a+q(dy)*c;
    if(test.l>=0.)Lo=coef(cen,q(dx),q(dy),q(0));
 }
 I w00=sq(p00),w01=sq(p01),w10=sq(p10),w11=sq(p11);
 I wz=(w11-w10-w01+w00)/(ha*hc);
 I wx=(w10-w00)/ha-wz*q(c.l),wy=(w01-w00)/hc-wz*q(a.l);
 Vec Q2=coef(w00-wx*q(a.l)-wy*q(c.l)-wz*q(a.l)*q(c.l),wx,wy,wz);
 I ss=q(0),ss2=q(0),avg0=q(0),avg1=q(0);
 for(int i=0;i<Dm;i++){
   ss2=ss2+Q2[i]*A.M[0][i]*C.M[0][i];
   avg0=avg0+Lo[i]*A.M[0][i]*C.M[0][i];
   avg1=avg1+Hi[i]*A.M[0][i]*C.M[0][i];
   for(int j=0;j<Dm;j++)ss=ss+Hi[i]*Hi[j]*A.M[i][j]*C.M[i][j];
 }
 return {Lo,Hi,rt(ss).h,rt(ss2).h,std::max(0.,avg0.l),avg1.h};
}
I tr(const Site&X,const Site&Y,const Site&Z,const Vec&a,const Vec&b,const Vec&c){
 I v=q(0);
 // a is xy, b is xu, c is yu.
 for(int i=0;i<Dm;i++)for(int j=0;j<Dm;j++)for(int k=0;k<Dm;k++)
   v=v+a[i]*b[j]*c[k]*X.M[i][j]*Y.M[i][k]*Z.M[j][k];
 return v;
}
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):4,m=argc>2?atoi(argv[2]):32;
 const int variant=argc>3?atoi(argv[3]):0; assert(variant>=0&&variant<=2);
 const std::array<double,4> S={-11./16,11./16,-11./16,11./16};
 const std::array<double,4> Qx={-.5,.5,-.25,.25}, Qy={-13./16,-9./16,-.125,.125}, Qu={9./16,13./16,-.125,.125};
 const std::array<double,4> Rx={-.5,.5,-.5,.5}, Ry={-11./16,-.25,-.5,.5}, Ru={.25,11./16,-.5,.5};
 assert((n==2||n==4||n==8)&&(m==8||m==16||m==32||m==64));
 init();
 std::vector<Site>X,Y,Z;
 for(int j=0;j<n;j++)for(int k=0;k<n;k++){
  X.push_back(moments(j,k,n,m,3,1,variant==2?Rx:variant==1?Qx:S));
  Y.push_back(moments(j,k,n,m,3,2,variant==2?Ry:variant==1?Qy:S));
  Z.push_back(moments(j,k,n,m,1,4,variant==2?Ru:variant==1?Qu:S));
 }
 int N=n*n;
 assert(N<=64);
 std::vector<P>A,B,C;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  A.push_back(makeP(X[i],Y[j],false));B.push_back(makeP(X[i],Z[j],false));
  C.push_back(makeP(Y[i],Z[j],true));
 }
 I lo=q(0),hi=q(0),f=q(0),f0=q(0);int wins=0;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){
  const auto &a=A[i*N+j],&b=B[i*N+k],&c=C[j*N+k];
  I x=tr(X[i],Y[j],Z[k],a.lo,b.lo,c.lo), y=tr(X[i],Y[j],Z[k],a.hi,b.hi,c.hi);
  I z=q(a.l2)*q(b.l2)*q(c.l2); f0=f0+z;
  z=q(std::min(a.l2,a.sec2))*q(std::min(b.l2,b.sec2))*q(std::min(c.l2,c.sec2));
  lo=lo+q(std::max(0.,x.l));hi=hi+q(std::min(y.h,z.h));f=f+z;
  wins+=y.h<z.h;
 }
 I norm=q(64)/(pi*rt(pi));
 printf("n=%d m=%d physical lower %.17g matched upper %.17g Finner-only upper %.17g Finner-envelope-square %.17g strict improved cells %d/%d\n",
        n,m,(norm*lo).l,(norm*hi).h,(norm*f).h,(norm*f0).h,wins,N*N*N);
}
