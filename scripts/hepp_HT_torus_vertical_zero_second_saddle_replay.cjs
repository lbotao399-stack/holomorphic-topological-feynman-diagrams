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
 let ex=P=>{let R=new Map();for(let [ab,c] of P)plus(R,moment(Math.floor(ab/10),ab%10,lin,qa),mul(Q(2),c));// moment() uses the harmonic unit 2π; the residue coefficient variables use 4π.
 return new Map([...R].map(([j,c])=>[j,mul(Q(2n**BigInt(j)),c)]));};
 return [xx,yy,X,Y,pmul(xx,xx),pmul(xx,yy),pmul(yy,yy),pmul(X,xx),pmul(Y,xx),pmul(X,yy),pmul(Y,yy),pmul(X,X),pmul(X,Y),pmul(Y,Y)].map(ex);
}


const neg=v=>mul(v,Q(-1)), sub=(p,q)=>add(p,neg(q)),div=([a,b],[c,d])=>Q(a*d,b*c);
const sq=x=>mul(x,x);
const T=Q(231,64), U=Q(3,8), gg=Q(-3,8);
let receipts=[],total=new Map();
for(let mode=0;mode<2;mode++){
 let mom=Array.from({length:14},()=>new Map());
 for(let s of [-1,1]){
 let tr=mode===0?[[s,3*s],[1,-5],[-1,5]]:[[s,-5*s],[1,3],[-1,-3]];
 stats(tr).forEach((v,i)=>plus(mom[i],v,Q(1,2)));
 }
 const iy=mode===0?Q(-5,8):Q(3,8), c1t=sub(Q(1),div(mul(U,iy),T));
 const H0=mul(Q(-2,3),gg), Hxx=mul(Q(28,27),gg), Hxyt=mul(Q(-2,9),c1t), Hyy=sub(mul(Q(4,3),iy),mul(Q(8,9),gg));
 const imsHx=mul(Q(-4,9),gg), imsHyt=mul(Q(-2,3),c1t);
 const bracket=add(mul(Q(-9,8),gg),mul(Q(1,3),iy));
 const imsLx=sub(mul(Q(103,54),gg),mul(Q(8,9),iy)), imsLyt=mul(Q(-35,12),c1t);
 const sums=new Map();
 function term(i,k,imag,coef){
   for(let [j,v] of mom[i]){
    const ph=(4-j%4+(imag?1:0))%4;
    if(ph%2)continue;
    plus(sums,new Map([[k-j,v]]),mul(coef,Q(ph===0?1:-1)));
   }
 }
 // Hessian c.x=t X, c.y=Y/8; kappa^2/2=K^2/(8T).
 term(4,2,false,mul(Hxx,Q(1,8)));term(5,2,false,mul(Hxyt,Q(1,32)));term(6,2,false,div(Hyy,mul(Q(512),T)));
 // (kappa^3/2) V gradH.c = K^3 times reduced imaginary coefficients.
 term(7,3,true,mul(imsHx,Q(1,16)));term(8,3,true,div(imsHx,mul(Q(1024),T)));
 term(9,3,true,mul(imsHyt,Q(1,128)));term(10,3,true,div(imsHyt,mul(Q(8192),T)));
 // kappa^4 H0 V^2/8.
 term(11,4,false,mul(H0,Q(1,128)));term(12,4,false,div(H0,mul(Q(4096),T)));term(13,4,false,div(H0,mul(Q(524288),sq(T))));
 // -kappa^2 linear V bracket.
 term(2,2,false,mul(bracket,Q(-1,4)));term(3,2,false,div(neg(bracket),mul(Q(256),T)));
 // -kappa center nabla L1.
 term(0,1,true,mul(imsLx,Q(-1,2)));term(1,1,true,mul(imsLyt,Q(-1,16)));
 plus(total,sums);
 receipts.push({mode,sums:[...sums].filter(([k,v])=>v[0]!==0n).map(([k,v])=>[k,v.map(String)])});
}
receipts.push({m1:[...total].filter(([k,v])=>v[0]!==0n).map(([k,v])=>[k,v.map(String)])});
plus(total,new Map([[0,Q(-2,9)]])); // m2 relative: 8/27*d.x*(a+b).x = -16U/27 = -2/9
receipts.push({net:[...total].filter(([k,v])=>v[0]!==0n).map(([k,v])=>[k,v.map(String)])});
console.log(JSON.stringify(receipts));
