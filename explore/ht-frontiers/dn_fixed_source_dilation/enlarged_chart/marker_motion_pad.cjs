'use strict';
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x,R=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);const g=gcd(x,y)*(y<0n?-1n:1n);return[x/g,y/g];};
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>R(a[0]*b[1],a[1]*b[0]),N=a=>R(-a[0],a[1]),S=(a,b)=>A(a,N(b)),P=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),L=(a,b)=>a[0]*b[1]<b[0]*a[1];
const W=R(13,8),b=R(25,16),V=R(576),Ca=R(298,100),Cwa=R(4313,1000),t=R(16,25),base=R(89,64);
const ang0=M(R(14),R(5,2)),ang1=M(R(14),A(R(1),M(R(32,9),A(M(R(25,8),R(3,8)),R(11,20))))),
 prim0=M(R(63,20),M(R(2),W)),prim1=M(R(1,2),A(M(R(27,4),M(R(1,10),M(R(2),W))),M(R(7),M(R(9,10),R(7,2))))),
 actualCa=A(M(R(51,128),R(22,7)),M(A(ang0,prim0),R(3,80))),actualCwa=M(A(ang1,prim1),R(3,80));
if(!L(actualCa,Ca)||!L(actualCwa,Cwa))throw Error('complete radial mixed bounds');
const Kprim=n=>A(M(D(R(n+3),b),Ca),Cwa),
s0=M(Kprim(0),D(M(R(20,3),P(W,3)),P(R(24),3))),s2=M(Kprim(2),D(M(R(20),M(P(W,2),P(M(R(2),W),2))),P(V,3))),
 rat=M(R(14,5),M(R(7,5),P(D(M(R(2),W),V),2)));
const tail=A(s0,D(s2,S(R(1),R(1,6000))));
if(!L(rat,R(1,6000)))throw Error('mode tail ratio');
const q=R(800,881),q2=P(q,2),g=D(R(1),S(R(1),q2)),n=102,
 cA=R(24,10000),f=n=>A(R(245),M(R(32),A(M(R(71,100),R(n)),R(3,2)))),
 omit=M(P(t,2),M(D(M(cA,P(q,n)),base),A(M(g,f(n)),M(M(q2,P(g,2)),S(f(n+2),f(n))))));
if(!L(tail,R(21,1000))||!L(omit,R(11,10000))||!L(A(tail,omit),R(22,1000)))throw Error('tested mixed omission not small');
function fmt(x){return Number(x[0]*10n**14n/x[1])/1e14;}
console.log(JSON.stringify({Ca:fmt(actualCa),Cwa:fmt(actualCwa),terminal:fmt(tail),omittedModes:fmt(omit),total:fmt(A(tail,omit)),use:.022}));