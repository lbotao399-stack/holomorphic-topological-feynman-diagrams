"use strict";
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
function Q(n,d=1){n=BigInt(n);d=BigInt(d);const h=g(n,d)*(d<0n?-1n:1n);return[n/h,d/h]}
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d);

const neg=a=>mul(a,Q(-1)), sub=(a,b)=>add(a,neg(b)), div=([a,b],[c,d])=>Q(a*d,b*c);
const sq=x=>mul(x,x), pow=(x,n)=>n?mul(x,pow(x,n-1)):Q(1), sum=A=>A.reduce(add,Q(0));
const vec=([a,b])=>[Q(a),Q(b)], dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i])));
const nv=a=>a.map(neg), vv=(a,b)=>a.map((x,i)=>sub(x,b[i]));

function trial(v,I,b,P,q){
 let dx=sub(mul(P,b),q),dy=neg(add(P,q)), c0=mul(dx,I[0]), c1=add(mul(dx,I[1]),mul(mul(dy,b),I[0])),c2=mul(dy,I[1]);
 let H0=mul(Q(-2,3),c0), gx=mul(Q(-4,9),c0),gy=mul(Q(-2,3),c1), hxx=mul(Q(28,27),c0),hxy=mul(Q(-2,9),c1),hyy=sub(mul(Q(4,3),c2),mul(Q(8,9),c0));
 let N=Q(0),L=add(b,sq(q));
 for(let j=0;j<3;j++){
  let DD=Q(1),BB=Q(0),CC=Q(0);let [x,y]=v[j];
  for(let l=0;l<3;l++)if(l!==j){let [dx,dy]=vv(v[j],v[l]),rho=div(add(mul(b,sq(dx)),sq(dy)),dx);DD=mul(DD,dx);BB=add(BB,rho);CC=add(CC,sq(rho));}
  let A1=neg(mul(b,sum([mul(b,mul(hxx,sq(x))),mul(Q(2),mul(hxy,mul(x,y))),mul(hyy,sq(y))])));
  let A2=neg(mul(add(mul(b,mul(gx,x)),mul(gy,y)),BB));
  let A3=mul(Q(1,4),mul(H0,add(sq(BB),CC)));
  N=add(N,div(sum([A1,A2,A3]),DD));
 }
 return N;
}



function f(b){let a=[Q(3),sub(mul(Q(2),b),Q(1))],v=[Q(1),mul(Q(2),b)],P=Q(2),q=Q(1);return sum([trial([a,v,nv(v)],v,b,P,q),trial([v,a,nv(a)],a,b,P,q),mul(Q(8,27),mul(sq(b),mul(sub(mul(P,b),q),Q(4))))]);}
let models=Array.from({length:6},()=>Q(0));
for(let j=1;j<=6;j++){let P=[Q(1)],d=1n;for(let k=1;k<=6;k++)if(j!==k){let U=Array.from({length:P.length+1},()=>Q(0));P.forEach((a,i)=>{U[i]=add(U[i],mul(a,Q(-k)));U[i+1]=add(U[i+1],a)});P=U;d*=BigInt(j-k);}P.forEach((a,i)=>models[i]=add(models[i],div(mul(a,f(Q(j))),Q(d))));}
console.log(JSON.stringify(models.map(a=>a.map(String))));
