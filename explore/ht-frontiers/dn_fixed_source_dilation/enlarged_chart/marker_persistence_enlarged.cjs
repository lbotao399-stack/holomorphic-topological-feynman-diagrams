'use strict';
const g=(x,y)=>y?g(y,x%y):x<0n?-x:x;
function R(x,y=1n){x=BigInt(x);y=BigInt(y);let p=g(x,y)*(y<0n?-1n:1n);return[x/p,y/p];}
const A=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>R(x[0]*y[0],x[1]*y[1]),D=(x,y)=>R(x[0]*y[1],x[1]*y[0]),S=(x,y)=>A(x,R(-y[0],y[1])),P=(x,k)=>R(x[0]**BigInt(k),x[1]**BigInt(k)),L=(x,y)=>x[0]*y[1]<y[0]*x[1];
const sum=x=>x.reduce(A,R(0)),t0=R(8,13),t1=R(400,617),wi=D(R(1),t0),q=D(M(R(2),t1),A(R(1),P(t1,2))),as=A(R(1),P(t0,2)),d=R(217,617),F=R(151,100),a=R(101,100),b0=R(313,500);
const gn=M(wi,A(R(1),wi)),gn2=M(M(R(2),P(wi,2)),A(R(1),wi)),g1=A(wi,gn),g2=sum([M(R(2),P(wi,2)),M(R(2),M(wi,gn)),M(R(2),P(gn,2)),gn2]);
const Ga=[R(1),R(6),R(70)],Ha=[R(1),R(43,10),R(33)];
if(!L(M(R(2),P(F,3)),R(7))||!L(A(P(F,3),M(R(3,2),M(a,P(F,2)))),R(7))||!L(g1,Ga[1])||!L(g2,Ga[2])||!L(gn,Ha[1])||!L(A(P(gn,2),gn2),Ha[2])||!L(t0,b0))throw Error('angular constants');
const e1=R(107,50),e2=R(24),s0=A(D(R(1),d),R(13,21)),s1=A(D(R(1),P(d,2)),R(169,441));
if(!L(D(R(3,4),d),e1)||!L(D(A(R(3,4),R(11,5)),P(d,2)),e2))throw Error('Gaussian ray constants');
const ud=[R(1),A(Ga[1],e1),sum([Ga[2],M(R(2),M(Ga[1],e1)),e2])].map(x=>M(R(11,2),x));
const up=[R(2),M(R(2),A(s0,Ha[1])),sum([M(R(6),s1),M(R(4),M(Ha[1],s0)),M(R(2),Ha[2])])].map(x=>M(R(63,5),x));
const Um=[R(32),R(245),R(2910)];
if(Um.some((x,i)=>!L(A(ud[i],up[i]),x)))throw Error('mixed active integral constants');
const gam=D(S(R(1),P(t0,2)),M(t0,as));
if(!L(gam,R(74,100))||!L(A(A(R(1),P(wi,2)),D(R(2),as)),R(51,10))||!L(A(R(2),D(R(2),as)),R(7,2)))throw Error('Gamma score constants');
const C=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;},Cat=j=>C(2*j,j)/BigInt(j+1),ca=j=>R(4n*Cat(j)+Cat(j+1),5n*4n**BigInt(j));
const sq=P(q,2),geom=D(R(1),S(R(1),sq)),j0=24,n0=2*j0;
function Poly(n){
 const a1=n===0?R(1):A(R(3,2),M(R(74,100),R(n))),
 a2=sum([M(R(55,100),R(n*n)),R(51*n,10),R(7,2)]);
 return [Um[0],A(Um[1],M(a1,Um[0])),sum([Um[2],M(R(2),M(a1,Um[1])),M(a2,Um[0])])];
}
const total=[R(0),R(0),R(0)];
for(let j=0;j<j0;j++){const w=D(M(ca(j),P(sq,j)),as);Poly(2*j).forEach((v,i)=>total[i]=A(total[i],M(w,v)));}
const tail=D(M(ca(j0),P(sq,j0)),as),v0=Poly(n0),v1=Poly(n0+2),v2=Poly(n0+4);
for(let i=0;i<3;i++) total[i]=A(total[i],M(tail,sum([M(v0[i],geom),M(S(v1[i],v0[i]),M(sq,P(geom,2))),M(A(S(v2[i],M(R(2),v1[i])),v0[i]),M(P(sq,2),P(geom,3)))])));
const F1=M(P(t1,2),total[1]),F2=A(M(P(t1,4),total[2]),M(R(2),M(P(t1,3),total[1]))),c1=R(154),c2=R(1200),eps=R(9,5000000);
const mL=S(R(9825,10000000),M(eps,c1)),mR=S(R(163053,100000000),M(eps,c1)),mH=S(R(731668032175n,10n**14n),M(eps,c2));
if(!L(total[0],R(37))||!L(F1,c1)||!L(F2,c2)||!L(R(12,100000),mL)||!L(R(77,100000),mR)||!L(R(109,100000),mH))throw Error('sensitivity cap or physical sign');
const A0=R(617,400), B0=R(13,8), RC=R(41,40), Ileft=S(R(7963077,10n**10n),M(c1,eps)), Iright=S(R(127132,10n**8n),M(c1,eps)), gap=S(R(2364,10n**8n),M(M(c1,eps),S(B0,A0)));
const CrLeft=S(R(11514,10n**9n),M(M(c1,eps),M(A0,S(RC,R(1))))), CrRight=S(R(35032,10n**9n),M(M(c1,eps),S(B0,D(B0,RC))));
const Mp=A(R(931,100000),M(c1,eps)),CrU=D(S(B0,D(gap,Mp)),A0);
if(!L(R(519,10n**6n),Ileft)||!L(R(994,10n**6n),Iright)||!L(R(771,10n**9n),A(gap,R(1,10n**18n)))||!L(R(8,10n**7n),CrLeft)||!L(R(24,10n**6n),CrRight)||!L(CrU,R(1053433,1000000)))throw Error('enlarged physical chart source persistence');
const fmt=x=>Number(x[0]*10n**16n/x[1])/1e16;
console.log(JSON.stringify({positiveMixedActiveCaps:Um.map(fmt),I_a_mix_upper:total.map(fmt),F_wa_upper:fmt(F1),F_wwa_upper:fmt(F2),margins:[mL,mR,mH].map(fmt),positiveExteriorMargins:[Ileft,Iright,gap].map(fmt), ratio1025Margins:[CrLeft,CrRight].map(fmt), criticalRatioUniformUpper:fmt(CrU)}));