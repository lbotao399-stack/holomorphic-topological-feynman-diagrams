'use strict';
const G=(a,b)=>b?G(b,a%b):a<0n?-a:a;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);const d=G(a,b)*(b<0n?-1n:1n);return [a/d,b/d];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,N(b)),P=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),
lt=(a,b)=>a[0]*b[1]<a[1]*b[0], sum=r=>r.reduce(A,R(0));


const d=R(16,25),W=R(8,5),r=R(1,180),v=R(576);
function Hbound(n){return A(M(R(7,5),M(R(n*n+5*n+6),P(d,2))),R(535,1000));}
const p0=M(M(M(R(4),P(W,2)),M(R(8),R(256,525))),R(2n,3n*24n**3n));
const tail0=M(p0,Hbound(0));
const q2=P(r,2),g=D(R(1),S(R(1),q2));
let Pn=Array.from({length:6},(_,i)=>{const n=2+2*i;return M(R((n+2)*(n+3)*(n+4),6),Hbound(n));}),ss=R(0);
for(let k=0;Pn.length;k++){ss=A(ss,M(Pn[0],M(P(q2,k),P(g,k+1))));Pn=Pn.slice(1).map((a,i)=>S(a,Pn[i]));}
const tail2=M(M(D(M(P(W,2),R(3,10)),v),q2),ss);
const tail=A(tail0,tail2), upper=A(A(R(19670302631617n,10n**14n),tail),R(561,100000)), dw=R(175,40064), grad=S(M(upper,dw),R(9825,10000000));
if(!lt(tail,R(77,10000))||!lt(upper,R(216,1000))||!lt(grad,R(-4,100000)))throw Error("terminal gradient comparison");
const show=a=>({num:String(a[0]),den:String(a[1]),value:Number(a[0])/Number(a[1])});
console.log(JSON.stringify({tail0:show(tail0),tailOther:show(tail2),tail:show(tail),physicalHessianUpper:show(upper),gradientUpper:show(grad)}));

const shape0=M(M(M(R(4),P(W,2)),M(R(8),R(256,525))),R(1));
const factor0=A(M(M(R(6),P(d,2)),S(M(R(14,10),R(2,3n*24n**3n)),M(R(34,10),R(1,2n*576n**2n)))),R(590,5n*24n**5n));
const stronger=A(M(shape0,factor0),tail2);
if(!lt(stronger,R(6726862376n,10n**12n)))throw Error("terminal v-dependent upper");
console.log(JSON.stringify({strongerTerminal:show(stronger)}));
