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

const D=([a,b],[c,d])=>Q(a*d,b*c), S=(a,b)=>add(a,mul(b,Q(-1))), sum=A=>A.reduce(add,Q(0)), sc=(A,k)=>plus(new Map(),A,k);
const tr=A=>new Map([...A].filter(([n])=>Math.floor(n/10)+n%10<=4));
function inv(A){let a=A.get(0),B=tr(sc(A,D(Q(-1),a)));B.delete(0);let R=poly([[0,0,1]]),P=R;for(let j=1;j<=4;j++){P=tr(pmul(P,B));R=plus(new Map(R),P);}return sc(R,D(Q(1),a));}

const pw=(x,n)=>n?mul(x,pw(x,n-1)):Q(1);
function chart(c0,c1,c2,m2){
 let X=poly([[0,0,-1],[1,0,1]]), Y=poly([[0,1,1]]), s=sc(plus(pmul(X,X),pmul(Y,Y)),Q(-1)),den;
 if(m2){let j=inv(plus(new Map(s),poly([[0,0,4]])));den=tr(pmul(tr(pmul(tr(pmul(j,j)),j)),inv(plus(new Map(s),poly([[0,0,9]])))));}
 else den=tr(pmul(inv(s),inv(plus(new Map(s),poly([[0,0,4]])))));
 let N=plus(plus(sc(pmul(X,X),c0),pmul(X,Y),c1),pmul(Y,Y),c2),H=tr(sc(pmul(N,den),Q(m2?8:2)));
 return (a,b)=>mul(H.get(10*a+b)||Q(0),Q(fac(a)*fac(b)));
}
function data(T,z){
 let [u,v,w]=T,x=T.map(c=>Number(c[0][0])/Number(c[0][1]));
 function comp(j){return new Map([[0,w[j]],[10,S(u[j],w[j])],[1,S(v[j],w[j])]])}
 let X=comp(0),Y=comp(1),norm=w=>sum([mul(w[0],w[0]),D(mul(w[1],w[1]),z)]);
 let V=plus(new Map([[0,norm(w)],[10,S(norm(u),norm(w))],[1,S(norm(v),norm(w))]]),plus(pmul(X,X),sc(pmul(Y,Y),D(Q(1),z))),Q(-1));
 let lin=x[0]-x[2],qa=x[1]-x[2];
 let ex=P=>{let R=new Map();for(let [ab,c] of P)plus(R,moment(Math.floor(ab/10),ab%10,lin,qa),mul(Q(2),c));return R};
 return {c:[X,Y],V,ex};
}
function evalMode(z,mode0){
 let a,b,dx,dy;
 if(!mode0){a=[Q(2),S(z,Q(1))];b=[Q(1),z];dx=S(z,Q(1));dy=Q(-2);}
 else {a=[Q(1),z];b=[Q(0),add(z,Q(1))];dx=mul(Q(-1),add(z,Q(1)));dy=Q(0);}
 function Hfor(I,m2){return chart(mul(dx,I[0]),sum([mul(dx,I[1]),mul(mul(z,dy),I[0])]),mul(dy,I[1]),m2);}
 let R=new Map();
 for(let mode=0;mode<2;mode++)for(let sign of [-1,1]){
  let A=mode===0?a:b,I=mode===0?b:a,H=Hfor(I,false),{c,V,ex}=data([A.map(x=>mul(x,Q(sign))),I,I.map(x=>mul(x,Q(-1)))],z);
  let V2=pmul(V,V),V3=pmul(V,V2),L=(x,y)=>sum([mul(Q(15,8),H(x,y)),mul(Q(3,2),H(x+1,y)),mul(Q(-1,2),H(x,y+2))]);
  function term(P,k,phase,coef,ny=0){coef=D(coef,pw(z,Math.ceil(ny/2)));for(let [j,v] of ex(P)){let q=((phase-j)%4+4)%4;if(q%2)continue;plus(R,new Map([[k-j,v]]),mul(Q(q===0?1:-1,2),coef));}}
  term(V2,4,0,mul(H(0,0),Q(3,4)));term(V3,6,0,mul(H(0,0),Q(-1,48)));
  term(V2,4,0,mul(H(1,0),Q(1,4)));term(V2,4,0,mul(L(0,0),Q(1,8)));
  for(let i=0;i<2;i++){
   let x=1-i,y=i;
   term(pmul(V2,c[i]),5,-1,mul(H(x,y),Q(-1,8)),y);
   term(pmul(V,c[i]),3,-1,mul(H(x,y),Q(5,4)),y);
   term(pmul(V,c[i]),3,-1,mul(H(x+1,y),Q(1,2)),y);
   term(pmul(V,c[i]),3,-1,mul(L(x,y),Q(1,2)),y);
   for(let l=0;l<2;l++){
    let X=x+1-l,Y=y+l,cc=pmul(c[i],c[l]);
    term(pmul(V,cc),4,-2,mul(H(X,Y),Q(-1,4)),Y);term(cc,2,-2,mul(L(X,Y),Q(1,2)),Y);
    for(let k=0;k<2;k++)term(pmul(cc,c[k]),3,-3,mul(H(X+1-k,Y+k),Q(-1,6)),Y+k);
   }
  }
 }
 let H=Hfor(a.map((x,i)=>add(x,b[i])),true);
 plus(R,new Map([[0,sum([mul(Q(-1),H(0,0)),mul(Q(-4),H(1,0)),mul(Q(-4),H(0,2))])]]));
 return R;
}
let models=Array.from({length:8},()=>new Map()),layers=[];
for(let j=1;j<=8;j++){
 let V=[Q(1)],d=1n;
 for(let k=1;k<=8;k++)if(j!==k){let U=Array.from({length:V.length+1},()=>Q(0));V.forEach((x,i)=>{U[i]=add(U[i],mul(Q(-k),x));U[i+1]=add(U[i+1],x)});V=U;d*=BigInt(j-k);}
 let val=plus(evalMode(Q(j),0),evalMode(Q(j),1)), mulB=Q(BigInt(j)**3n);
 V.forEach((x,i)=>plus(models[i],val,mul(D(x,Q(d)),mulB)));
}
const result=models.map(m=>[...m].filter(([j,v])=>v[0]!==0n).map(([j,v])=>[j,v.map(String)]));
console.log(JSON.stringify(result));
