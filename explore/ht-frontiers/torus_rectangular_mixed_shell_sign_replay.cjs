"use strict";
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
function Q(n,d=1){n=BigInt(n);d=BigInt(d);const h=g(n,d)*(d<0n?-1n:1n);return[n/h,d/h]}
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d);

const neg=a=>mul(a,Q(-1)), sub=(a,b)=>add(a,neg(b)), div=([a,b],[c,d])=>Q(a*d,b*c);
const sq=x=>mul(x,x), pow=(x,n)=>n?mul(x,pow(x,n-1)):Q(1), sum=A=>A.reduce(add,Q(0));
const vec=([a,b])=>[Q(a),Q(b)], dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i])));
const nv=a=>a.map(neg), vv=(a,b)=>a.map((x,i)=>sub(x,b[i]));

function trial(v,I,b){
 let dx=sub(b,Q(1)),dy=Q(-2), c0=mul(dx,I[0]), c1=add(mul(dx,I[1]),mul(mul(dy,b),I[0])),c2=mul(dy,I[1]);
 let H0=mul(Q(-2,3),c0), gx=mul(Q(-4,9),c0),gy=mul(Q(-2,3),c1), hxx=mul(Q(28,27),c0),hxy=mul(Q(-2,9),c1),hyy=sub(mul(Q(4,3),c2),mul(Q(8,9),c0));
 let N=Q(0),L=add(b,Q(1));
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
function fn(b){
 let a=[Q(2),sub(b,Q(1))],v=[Q(1),b];
 let N=sum([trial([a,v,nv(v)],v,b),trial([v,a,nv(a)],a,b),mul(Q(8,9),mul(sq(b),sub(b,Q(1))))]);
 let Opp=mul(mul(sq(b),add(b,Q(1))),add(Q(86,27),div(Q(10,9),b)));
 return [N,add(N,Opp)];
}
let p1=Array.from({length:6},()=>Q(0)), p2=Array.from({length:6},()=>Q(0));
for(let j=1;j<=6;j++){
 let A=[Q(1)],D=1n;
 for(let k=1;k<=6;k++)if(j!==k){let V=Array.from({length:A.length+1},()=>Q(0));A.forEach((a,i)=>{V[i]=add(V[i],mul(a,Q(-k)));V[i+1]=add(V[i+1],a)});A=V;D*=BigInt(j-k);}
 let F=fn(Q(j));A.forEach((a,i)=>{p1[i]=add(p1[i],div(mul(a,F[0]),Q(D)));p2[i]=add(p2[i],div(mul(a,F[1]),Q(D)))});
}
const out={primary:p1.map(x=>x.map(String)),total:p2.map(x=>x.map(String)),b1:fn(Q(1)).map(x=>x.map(String)),b4:fn(Q(4)).map(x=>x.map(String))};
console.log(JSON.stringify(out));
