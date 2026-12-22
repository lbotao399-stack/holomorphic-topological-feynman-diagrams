'use strict';
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x,R=(x,y=1n)=>{x=BigInt(x);y=BigInt(y);const g=gcd(x,y)*(y<0n?-1n:1n);return[x/g,y/g];};
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>R(a[0]*b[1],a[1]*b[0]),N=a=>R(-a[0],a[1]),S=(a,b)=>A(a,N(b)),P=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),L=(a,b)=>a[0]*b[1]<b[0]*a[1];
const a=R(617,400),b=R(500,313),B=R(13,8),V=R(576),ell=R(2364,100000000),hi=R(931,100000),threshold=R(10299,10000);
const h=n=>A(A(M(R(173,100),D(R(n*n+5*n+7),P(b,2))),M(R(568,1000),D(R(n+3),b))),R(532,1000));
const U0=M(h(0),D(M(R(20,3),P(B,3)),P(R(24),3))),U2=M(h(2),D(M(R(20),M(P(B,2),P(M(R(2),B),2))),P(V,3)));
const geom=D(R(1),S(R(1),R(1,5000))),rt=M(R(14,5),M(R(13,6),P(D(M(R(2),B),V),2)));
const tail=A(U0,M(U2,geom)),maxHi=A(R(250767,100000000),M(S(B,b),A(A(R(232,1000),R(1587,1000000)),R(132,10000)))),
upper=D(S(B,D(ell,hi)),a);
if(!L(rt,R(1,5000))||!L(tail,R(132,10000))||!L(maxHi,hi)||!L(D(b,a),upper)||!L(threshold,upper))throw Error('critical ratio bracket');
const o=x=>({n:String(x[0]),d:String(x[1]),approx:Number(x[0])/Number(x[1])});
console.log(JSON.stringify({terminalHessian:o(tail),rightSlopeUpper:o(maxHi),criticalUpper:o(upper)}));