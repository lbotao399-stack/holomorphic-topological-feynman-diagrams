'use strict';
const g=(x,y)=>y?g(y,x%y):x<0n?-x:x;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);let g0=g(a,b)*(b<0n?-1n:1n);return[a/g0,b/g0];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>R(a[0]*b[1],a[1]*b[0]),N=a=>R(-a[0],a[1]),S=(a,b)=>A(a,N(b)),P=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),L=(a,b)=>a[0]*b[1]<b[0]*a[1],sum=x=>x.reduce(A,R(0));
const p=R(9,32), q=R(16,5), r=R(71,5), s=R(181,25), el=S(r,D(s,R(3))),ew=A(p,D(q,R(3))),ewl=S(R(65,4),D(R(437,40),R(3))),ewel=sum([M(p,r),D(S(M(q,r),M(p,s)),R(3)),N(D(M(q,s),R(5)))]);
const b=R(99,40),b1=R(139,40),b2=R(179,40),
 angularA=M(R(27),A(M(R(2),b),M(R(1,2),M(b1,el)))),
 angularW=M(R(27),A(M(R(2),A(M(b1,ew),R(1))),M(R(1,2),sum([M(b2,ewel),M(b1,ewl),el])))),
 c3=A(P(R(13,5),3),P(R(3,5),3)),c2=A(P(R(13,5),2),P(R(3,5),2)),c4=A(P(R(13,5),4),P(R(3,5),4)),
 primitiveA=M(R(63,20),c3),
 primitiveW=M(R(1,2),A(M(R(27,40),c3),M(R(63,10),A(M(R(3),c2),M(R(1,32),c4))))),
 thetaA=A(M(R(81,2),R(64,25)),M(R(81,8),R(128,25))),
 thetaW=A(M(R(81,2),R(16,5)),M(R(27,4),A(M(R(5,2),M(R(128,25),R(16,5))),M(R(3,2),R(32,5))))),
 ra=sum([angularA,primitiveA,M(R(2),thetaA)]),rw=sum([angularW,primitiveW,M(R(2),thetaW)]);
if(!L(A(ra,R(36)),R(1090))||!L(rw,R(2913)))throw Error('explicit radial head caps');
const V=R(576),rootV=R(24),loW=R(6281,4000),hiW=R(12661,8000),
 zmax=R(1,192),sB=R(33,500),sD=R(73,1000),alpha=R(17,10);
if(!L(D(hiW,rootV),sB)||!L(D(R(64,25),A(V,R(89,25))),zmax))throw Error('terminal pins');
const Bpoly=[354,-3636,-15390,-24960,-20736,-8832,-1536],
 Dpoly=[945,-10665,-24885,-26595,-16128,-5376,-768];
const ev=(row,s)=>sum(row.map((v,i)=>M(R(v),P(s,i))));
if(!L(R(0),ev(Bpoly,sB))||!L(R(0),ev(Dpoly,sD)))throw Error('terminal zero-pin relative polynomials');
const K0ratio=D(A(S(R(2),M(R(10),zmax)),M(R(4,5),S(R(1),zmax))),hiW),K2ratio=D(S(R(4),M(R(14),zmax)),hiW);
if(!L(alpha,K0ratio)||!L(alpha,K2ratio))throw Error('positive native log score lower');
const e9lo=(()=>{let y=R(1),x=y;for(let i=1;i<=20;i++){y=M(y,R(9,i));x=A(x,y);}return x;})();
if(!L(R(8000),e9lo)||!L(R(5,4),M(R(51,128),R(314159,100000)))||!L(R(21,2),M(R(27,8),R(314159,100000))))throw Error('elementary terminal constants');
const A0a=M(R(1,2),A(M(R(1,4),R(9,5)),M(R(27,4),A(R(1,10),M(R(2),M(R(8,5),R(9,10))))))),
 A0wa=M(R(27,4),R(9,10)),ca2=A(M(R(1090),R(9,20)),M(R(3,1000),A(M(R(4),A(R(46),A0a)),R(11,2)))),cwa2=A(M(R(2913),R(9,20)),M(R(3,1000),M(R(4),A(R(115),A0wa))));
if(!L(M(R(9,10),A0a),R(927,100))||!L(M(R(9,10),A0wa),R(547,100))||!L(ca2,R(492))||!L(cwa2,R(1313)))throw Error('integrated marker head/tail');
const h0=M(alpha,R(5,4)),h1=A(M(alpha,R(927,100)),R(547,100)),h2=M(alpha,R(21,4)),h3=A(M(alpha,R(492)),R(1313));
const comparison=S(h0,A(D(h1,rootV),D(h3,P(rootV,3))));
if(!L(R(0),comparison)||!L(R(0),S(R(5,4),A(D(R(927,100),rootV),D(R(492),P(rootV,3))))))throw Error('pointwise negative marker derivative terminal');
const KF=M(D(M(R(4096),P(loW,3)),R(525)),S(R(1),M(R(11,2),D(R(89,25),V))));
const kMass=D(M(R(2,3),KF),P(rootV,3)),
 HAvg=sum([h0,N(M(h1,R(3,96))),M(h2,D(R(3,5),V)),N(D(M(h3,R(1,2)),P(rootV,3)))]),
 savings=M(kMass,HAvg);
const ht=S(savings,A(R(1319313,10n**9n),R(608,10n**6n)));
if(!L(R(19604,10n**7n),savings)||!L(R(33,10n**6n),ht))throw Error('complete signed ambient marker derivative sign');
const fmt=x=>Number(x[0]*10n**16n/x[1])/1e16;
console.log(JSON.stringify({raIncludingConstantError:fmt(A(ra,R(36))),rwa:fmt(rw),savings:fmt(savings),strictNegativeMargin:fmt(ht),nativeK0Lower:fmt(kMass),pointwiseNegativeMargin:fmt(comparison),K0ratio:fmt(K0ratio)}));