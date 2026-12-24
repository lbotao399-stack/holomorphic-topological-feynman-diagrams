"use strict";
const S=10n**32n, up=(x,y)=>(x+y-1n)/y;
function sqrtUp(x){let lo=0n,hi=1n;while(hi*hi<x)hi*=2n;
 while(hi-lo>1n){const m=(lo+hi)/2n;if(m*m>=x)hi=m;else lo=m;}return hi;}
function srlo(a,b=1n){return sqrtUp(up(S*S*a,b))-1n;}
function srhi(a,b=1n){return sqrtUp(up(S*S*a,b));}
function unitlog(a,b){
 const p=a-b,q=a+b;let t=0n; const J=80;
 for(let j=0;j<J;j++){const m=BigInt(2*j+1);t+=up(2n*S*p**m,q**m*m);}
 const m=BigInt(2*J+1);
 return t+up(2n*S*p**m*q*q,q**m*m*(q*q-p*p));
}
function loghi(a,b=1n){let k=0n;while(a>2n*b){k++;b*=2n;}return k*unitlog(2n,1n)+unitlog(a,b);}
function B(a,b){
 const L=loghi(b,a),I=up(L*(b*b-a*a)-2n*S*(b*b+a*a)+4n*S*a*b,4n*a*b);
 return up(56n*srhi(355n,113n)*srhi(b,a)*b*b*I,15n*a*a*S*S);
}
function bound(K,a,b){
 const n=BigInt(K+1),root=srlo(n);
 const jf=up(srhi(355n,113n*n)*(2n*S+loghi(106n*n,333n)),S);
 const jo=up(3n*srhi(710n,113n)*S,root)+up(4n*srhi(2n)*(2n*S+loghi(n)),n*S);
 const ah=srhi(355n,113n*n),al=srlo(333n,106n*n);
 const jfc=up(2n*ah*(loghi(4n*S,al)-S+2n*ah),S);
 const nquart=sqrtUp(root*S)-1n;
 const ot=up(3n*srhi(355n,113n)*S,root)+up(5n*sqrtUp(2n*srhi(355n,113n)*S)*S*S,root*nquart);
 const ell=up(loghi(n,4n),2n);
 const ot2=up(3n*srhi(355n,113n)*S,root)+up(9n*S+10n*ell+up(ell*ell,S),2n*n);
 const Jf=[jf,jfc,up(4n*S,3n)].reduce((a,b)=>a<b?a:b), Jo=[jo,ot,ot2,up(14n*S,9n)].reduce((a,b)=>a<b?a:b);
 const v=up((up(32n*355n*Jf,113n)+256n*Jo)*b*S,(b-a)*root);
 return 3n*B(a,b)+v;
}
function fmt(x,d=9n){const y=up(x,S/10n**d),z=10n**d;return (y/z)+"."+String(y%z).padStart(Number(d),"0");}

function unitloglo(a,b){
 const p=a-b,q=a+b;let t=0n;for(let j=0;j<40;j++){const m=BigInt(2*j+1);t+=2n*S*p**m/(q**m*m);}return t;
}
function loglo(a,b=1n){let k=0n;while(a>2n*b){k++;b*=2n;}return k*unitloglo(2n,1n)+unitloglo(a,b);}
function Vlog(a,D){
 const n=(D*D-a*a),m=-2n*S*(D*D+a*a)+4n*S*a*D,den=4n*a*D;
 return [(loglo(D,a)*n+m)/den,up(loghi(D,a)*n+m,den)];
}
const D=1000n, vs=[],zp=[],G=[];
for(let a=350n;a<=D;a++){
 const i=Number(a),r=srlo(a,D);
 vs[i]=Vlog(a,D);
 zp[i]=up(S*S*D*D,r*a*a);
 G[i]=a===D?null:up(S*S*D,r*(D-a));
}
function Bn(K){
 const N=BigInt(K+1),den=7n*(S*333n/106n)*srlo(333n,106n)*srlo(N);
 const p=up(64n*S**4n,den), C=up(56n*srhi(355n,113n),15n);
 const out=[];
 let total=0n;
 for(let i=999;i>=350;i--){
  const gg=G[i+1]===null?S:up(p*(G[i]>G[i+1]?G[i]:G[i+1]),S),cap=gg<S?gg:S;
  total+=up((vs[i][1]-vs[i+1][0])*zp[i]*cap*C,S**3n);
  out[i]=total;
 }return out;
}

for(const K of [100,512,1024,2048,4096,10000,100000]){
 const bs=Bn(K);let best=null, selected=0n,hiPart=0n;
 for(let a=35n;a<=90n;a++){const bh=B(a,100n), bn=bs[Number(10n*a)], high=bn<bh?bn:bh;
 const v=bound(K,a,100n)-3n*bh+3n*high;
 if(best===null||v<best){best=v;selected=a;hiPart=3n*high;}}
 console.log(K,selected+"/100",fmt(best),fmt(hiPart));
}
