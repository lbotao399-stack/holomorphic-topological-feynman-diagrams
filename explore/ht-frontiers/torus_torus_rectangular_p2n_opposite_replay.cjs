"use strict";
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
function Q(n,d=1){n=BigInt(n);d=BigInt(d);const h=g(n,d)*(d<0n?-1n:1n);return[n/h,d/h]}
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d);
const fac=n=>n<=1?1n:BigInt(n)*fac(n-1), bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
const sign=k=>k%2?-1n:1n;
const plus=(A,B,k=Q(1))=>{for(let [u,v] of B)A.set(u,add(A.get(u)||Q(0),mul(k,v)));return A};
const I=(n,k)=>{if(!k)return new Map([[0,Q(1,n+1)]]);if(!n)return new Map();let R=new Map([[1,Q(1,k)]]);for(let [i,v] of I(n-1,k))R.set(i+1,mul(v,Q(-n,k)));return R};
function moment(a,b,L,M){
 let R=new Map(); if(!M){for(let t=0;t<=b+1;t++)plus(R,I(a+t,L),Q(sign(t)*bin(b+1,t),b+1));return R}
 for(let r=0;r<=b;r++){
 let coeff=Q(sign(r)*fac(b)/fac(b-r),BigInt(M)**BigInt(r+1));
 for(let j=0;j<=b-r;j++)for(let [n,v] of I(a+j,L-M))plus(R,new Map([[n+r+1,v]]),mul(coeff,Q(bin(b-r,j)*sign(j))));
 if(r===b)for(let [n,v] of I(a,L))plus(R,new Map([[n+r+1,v]]),mul(coeff,Q(-1)));
 }
 return R;
}
const poly=(xs)=>new Map(xs.map(([a,b,v])=>[10*a+b,Q(v)]));
function pmul(A,B){let C=new Map();for(let [a,x] of A)for(let [b,y] of B)C.set(a+b,add(C.get(a+b)||Q(0),mul(x,y)));return C}

const D=([a,b],[c,d])=>Q(a*d,b*c),S=(a,b)=>add(a,mul(b,Q(-1))),pw=(x,n)=>n?mul(x,pw(x,n-1)):Q(1),neg=x=>mul(x,Q(-1)),sum=A=>A.reduce(add,Q(0));
function moments(z,A,B,mode,sgn){
 const wlab=mode===0?B:A, slab=mode===0?A:B;
 let x=poly([[0,0,-1],[1,0,sgn+1],[0,1,2]]);
 let y=new Map([[0,neg(wlab)],[10,add(mul(Q(sgn),slab),wlab)],[1,mul(Q(2),wlab)]]);
 let rawy=new Map([[0,pw(wlab,2)],[10,S(pw(slab,2),pw(wlab,2))]]);
 let V=plus(plus(poly([[0,0,1]]),pmul(x,x),Q(-1)),plus(rawy,pmul(y,y),Q(-1)),D(Q(1),z));
 let ex=P=>{let R=new Map();for(let[ab,c]of P)plus(R,moment(Math.floor(ab/10),ab%10,sgn+1,2),mul(Q(2),c));return new Map([...R].map(([j,c])=>[j,mul(Q(2n**BigInt(j)),c)]));};
 return {c:[x,y],V,ex};
}
function opp(z){
 const A=add(mul(Q(2),z),Q(1)),B=mul(Q(-2),z),dx=neg(A),dy=Q(1),R=new Map();
 for(let mode=0;mode<2;mode++)for(let sg of [-1,1]){
  const I=mode===0?B:A, ss=mode===0?1:-1,
  c0=dx,c1=add(mul(dx,I),z),c2=I,H0=mul(Q(-2,3),c0), Hxx=mul(Q(28,27),c0), Hxy=mul(Q(-2,9),c1), Hyy=S(mul(Q(4,3),c2),mul(Q(8,9),c0)),
  Hx=mul(Q(-4,9),c0),Hy=mul(Q(-2,3),c1),Lx=S(mul(Q(103,54),c0),mul(Q(8,9),c2)),Ly=mul(Q(-35,12),c1),br=add(mul(Q(-9,8),c0),mul(Q(1,3),c2));
  let {c,V,ex}=moments(z,A,B,mode,sg);
  function term(P,k,phase,coef,ny=0){coef=D(coef,pw(z,Math.ceil(ny/2)));for(let [j,v] of ex(P)){let q=((phase-j)%4+4)%4;if(q%2)continue;plus(R,new Map([[k-j,v]]),mul(Q(q===0?ss:-ss,2),coef));}}
  term(pmul(V,V),4,0,mul(H0,Q(1,128)));term(V,2,0,mul(br,Q(-1,4)));
  for(let i=0;i<2;i++){
   term(pmul(V,c[i]),3,1,mul(i?Hy:Hx,Q(1,16)),i);
   term(c[i],1,1,mul(i?Ly:Lx,Q(-1,2)),i);
   for(let j=0;j<2;j++)term(pmul(c[i],c[j]),2,0,mul(i+j===0?Hxx:i+j===1?Hxy:Hyy,Q(1,8)),i+j);
  }
 }
 // m2 for this pair: d.x*(a+b).x=0. Whole expression still divided by (4b+1).
 return R;
}
let models=Array.from({length:6},()=>new Map());
for(let j=1;j<=6;j++){
 let P=[Q(1)],d=1n;
 for(let k=1;k<=6;k++)if(j!==k){let U=Array.from({length:P.length+1},()=>Q(0));P.forEach((a,i)=>{U[i]=add(U[i],mul(Q(-k),a));U[i+1]=add(U[i+1],a)});P=U;d*=BigInt(j-k);}
 P.forEach((x,i)=>plus(models[i],opp(Q(j)),mul(D(x,Q(d)),Q(j*j))));
}
const result=models.map(m=>[...m].filter(([k,v])=>v[0]!==0n).map(([k,v])=>[k,v.map(String)]));
console.log(JSON.stringify(result));

if(JSON.stringify(result)!==JSON.stringify([[],[[0,["5","18"]]],[[0,["4","9"]]],[[0,["-8","3"]]],[],[]]))throw Error("Corrected Laurent replay mismatch");
