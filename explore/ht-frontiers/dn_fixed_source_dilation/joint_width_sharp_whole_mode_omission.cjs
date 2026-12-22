'use strict';
const G=(a,b)=>b?G(b,a%b):a<0n?-a:a;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);const d=G(a,b)*(b<0n?-1n:1n);return [a/d,b/d];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,N(b)),P=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),
lt=(a,b)=>a[0]*b[1]<a[1]*b[0], sum=r=>r.reduce(A,R(0));
const amin=R(881,400), q=R(800,881), q2=P(q,2),geo=D(R(1),S(R(1),q2)),ca=R(91,35700), iw=R(16,25),
CD=M(R(227,512),R(22,7)), sqrtpi=R(9,5),wb=[R(9,16),R(41,16)], choose=(n,k)=>n===2&&k===1?2:1;
const Gs=[R(1),R(1),R(2)],Ps=[R(9,10),R(1),R(1)],KG=[1,6,40],KP=[1,4,20],ac=[R(0),R(0),R(0)],ap=[R(0),R(0),R(0)];
for(const nu of wb){
 const gx=[R(1),D(R(3,4),nu),D(R(3),P(nu,2))],
       px=[sqrtpi,D(M(R(2),sqrtpi),nu),D(M(R(6),sqrtpi),P(nu,2))];
 for(let i=0;i<3;i++)for(let j=0;j<=i;j++){
  ac[i]=A(ac[i],M(M(D(CD,R(2)),R(choose(i,j))),M(Gs[j],gx[i-j])));
  ap[i]=A(ap[i],M(M(R(5,4),R(choose(i,j))),M(Ps[j],px[i-j])));
 }
}
const inte=Array.from({length:3},(_,i)=>sum(Array.from({length:i+1},(_,k)=>
 M(M(R(choose(i,k)),P(iw,k)),A(M(R(KG[k]),ac[i-k]),M(R(KP[k]),ap[i-k]))))));
const coeff=[ [R(500,313)],[R(1),R(1)],[R(0),R(2),R(3,5)]], rs=[R(1),M(R(3,8),iw),M(R(9,16),P(iw,2))];
function ar(n){
 let l=R(0);
 for(let i=0;i<=2;i++)for(let j=0;j<=2-i;j++){
  const k=2-i-j, mu=R(choose(2,i)*choose(2-i,j));
  for(let p=0;p<coeff[i].length;p++){
   let nr=R(1);for(let z=1;z<=p;z++)nr=M(nr,R(n+z));
   l=A(l,M(M(M(mu,rs[j]),inte[k]),M(coeff[i][p],D(nr,P(amin,p)))));
  }
 }
 return l;
}
function evenSum(f,deg,start){
 let rows=Array.from({length:deg+1},(_,i)=>f(start+2*i)),x=R(0);
 for(let k=0;rows.length;k++){
  x=A(x,M(rows[0],M(P(q2,k),P(geo,k+1))));
  rows=rows.slice(1).map((a,i)=>S(a,rows[i]));
 }
 return M(x,P(q,start));
}

function catalan(j){let c=1n;for(let t=0;t<j;t++)c=c*BigInt(2*(2*t+1))/BigInt(t+2);return c;}
function exactCA(j){const t=catalan(j),v=catalan(j+1);return R(4n*(4n*t+v),5n*4n**BigInt(j+1));}
function weighted(f){
 let x=R(0);for(let j=51;j<95;j++)x=A(x,M(M(exactCA(j),P(q,2*j)),f(2*j)));
 return A(x,M(exactCA(95),evenSum(f,2,190)));
}
const active=D(weighted(ar),amin),XX=R(64,25);

const br=n=>A(A(M(R(n+1),A(M(R(n),P(S(XX,R(1)),2)),S(M(R(6),XX),R(2)))),S(M(R(4*n+6),XX),R(4*n+10))),R(8));
const bound=M(R(101,2800),weighted(br)),tot=A(active,bound),low=S(R(28496729892n,10n**12n),tot);
if(!(lt(exactCA(51),R(91,35700))&&lt(active,R(4693140,10n**9n))&&lt(bound,R(922230,10n**9n))&&lt(tot,R(5623,10n**6n))&&lt(R(2287,10n**5n),low)))throw Error("modal budget");
const show=a=>({num:String(a[0]),den:String(a[1]),down:Number(a[0]*10n**13n/a[1])/1e13});
console.log(JSON.stringify({inte:inte.map(show),active:show(active),boundary:show(bound),total:show(tot),positiveLower:show(low)}));