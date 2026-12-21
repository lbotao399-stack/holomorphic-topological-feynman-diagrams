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

function stats(tr){
 let [u,v,w]=tr;
 let xx=poly([[0,0,w[0]],[1,0,u[0]-w[0]],[0,1,v[0]-w[0]]]);
 let yy=poly([[0,0,w[1]],[1,0,u[1]-w[1]],[0,1,v[1]-w[1]]]);
 let xraw=poly([[0,0,w[0]**2],[1,0,u[0]**2-w[0]**2],[0,1,v[0]**2-w[0]**2]]);
 let X=plus(xraw,pmul(xx,xx),Q(-1)), Y=plus(poly([[0,0,w[1]**2],[1,0,u[1]**2-w[1]**2],[0,1,v[1]**2-w[1]**2]]),pmul(yy,yy),Q(-1));
 let p=xx, lin=u[0]-w[0],qa=v[0]-w[0];
 let ex=P=>{let R=new Map();for(let [ab,c] of P)plus(R,moment(Math.floor(ab/10),ab%10,lin,qa),mul(Q(2),c));return R};
 return [pmul(xx,xx),pmul(xx,yy),pmul(yy,yy),pmul(X,xx),pmul(Y,xx),pmul(X,yy),pmul(Y,yy),pmul(X,X),pmul(X,Y),pmul(Y,Y)].map(ex);
}

function get(mode,A,B){
 let out=Array.from({length:10},()=>new Map());
 for(let s of [-1,1]){
 let tr=mode===0?[[s,s*A],[0,B],[0,-B]]:[[0,s*B],[1,A],[-1,-A]];
 stats(tr).forEach((v,i)=>plus(out[i],v,Q(1,2)));
 }
 return out;
}
const models=[];
for(let mode of [0,1]){
 let degrees=[0,1,2,0,2,1,3,0,2,4], model=[];
 for(let idx=0;idx<10;idx++){
 let deg=degrees[idx], points=[];
 for(let A=0;A<=deg;A++)points.push(get(mode,A,1)[idx]);
 let cs=Array.from({length:deg+1},()=>new Map());
 for(let r=0;r<=deg;r++){
  let poly=[Q(1)],den=1n;
  for(let t=0;t<=deg;t++)if(t!==r){let newP=Array.from({length:poly.length+1},()=>Q(0));poly.forEach((v,i)=>{newP[i]=add(newP[i],mul(v,Q(-t)));newP[i+1]=add(newP[i+1],v)});poly=newP;den*=BigInt(r-t)}
  poly.forEach((p,j)=>plus(cs[j],points[r],mul(p,Q(1,den))));
 }
 model.push(cs.map((m,j)=>[j,deg-j,[...m].filter(([k,v])=>v[0]!==0n).map(([k,v])=>[k,v.map(String)])]).filter(x=>x[2].length));
 }
 models.push(model);
}
console.log(JSON.stringify(models));
