'use strict';
/* Node >= 12. No dependencies. Pure directed interval arithmetic. */
function lorentzianProof(){
const C=n=>new Map([[0,BigInt(n)]]),X=new Map([[1,1n]]),Y=new Map([[32,1n]]);
function A(a,b){let r=new Map(a);for(const[k,v]of b){let x=(r.get(k)??0n)+v;if(x)r.set(k,x);else r.delete(k)}return r;}
const S=(a,b)=>A(a,new Map([...b].map(([k,v])=>[k,-v])));
function M(a,b){let r=new Map();for(const[i,x]of a)for(const[j,y]of b){let z=(r.get(i+j)??0n)+x*y;if(z)r.set(i+j,z);else r.delete(i+j)}return r;}
const P=(...a)=>a.reduce(M,C(1)),sq=x=>M(x,x);
const out={};
for(const sign of ["rho","sigma"]){
 let r=sign==="rho"?A(X,Y):X,s=sign==="sigma"?A(X,Y):X,m=A(X,Y),L=A(A(m,r),s),ss=A(r,s);
 let D=P(L,A(sq(L),C(1))),Q=A(A(P(C(2),sq(L)),P(C(2),ss,L)),A(C(1),P(C(4),r,s))),Qs=A(A(P(C(6),L),P(C(2),ss)),P(C(4),r)),Ds=A(P(C(3),sq(L)),C(1)),R=A(C(1),P(C(12),sq(s))),W=P(s,A(C(1),P(C(4),sq(s))));
 const T=S(P(Q,D,R),P(S(P(Qs,D),P(Q,Ds)),W));
 const H=A(P(C(3),A(A(sq(L),P(ss,L)),P(C(2),r,s)),L),P(C(2),sq(s),A(L,P(C(3),r))));
 const pos=S(P(C(2),H,sq(D),R),P(C(3),P(L,L,L,L),T));
 if([...pos.values()].some(x=>x<0n))throw Error("negative bivariate coefficient");
 const ct=sign==="rho"?22:24;if(pos.size!==ct)throw Error("support changed");
 const gap=S(P(m,C(20),pos,A(C(1),P(C(8),sq(m)))),P(C(54),P(L,L,L,L),sq(D),R));
 if(gap.size!==(sign==="rho"?38:40)||[...gap.values()].some(x=>x<0n))throw Error("uniform gap certificate failed");
 r=sign==="rho"?C(1):X;s=sign==="sigma"?C(1):X;L=A(C(2),X);
 const H1=A(P(C(3),A(A(sq(L),P(A(r,s),L)),P(C(2),r,s)),L),P(C(2),sq(s),A(L,P(C(3),r))));
 const n=sign==="rho"?1:2,d=sign==="rho"?15:13,p=sign==="rho"?3:5,q=sign==="rho"?4:6;
 const U=S(P(S(C(p*d),P(C(q*n),sq(X))),C(3),P(L,L,L,L)),P(C(q*d),H1));
 const V=Array.from({length:5},(_,i)=>U.get(i+2)??0n);
 if(U.size!==5||[...U.keys()].some(k=>k<2||k>6))throw Error("support in k2 expected");
 const h=V.slice(2).reduce((a,b)=>b<0n?a+b:a,V[1]);
 if(V[0]+(h<0n?h:0n)<=0n)throw Error("ratio inequality failed");
 out[sign]={nonnegativeBivariateCoefficients:ct,ratioPolynomialAfterK2:V.map(String)};
}
let pn=355n,pd=113n,sn=177246n,sd=100000n;if(sn*sn*pd<=pn*sd*sd)throw Error("sqrt pi");
let iN=601n*pn*pn*4680n-361n*3120n*pd*pd,iD=3120n*4680n*pd*pd;
if(pn*pn*sn*iN>=32n*pd*pd*sd*iD)throw Error("upper not below 32");return out;
}

lorentzianProof();
const S=10n**32n, C=n=>{n=BigInt(n)*S;return [n,n];};
const f=(n,d)=>n>=0n?n/d:(n-d+1n)/d;
const a=(x,y)=>[x[0]+y[0],x[1]+y[1]],b=(x,y)=>[x[0]-y[1],x[1]-y[0]];
function m(x,y){const q=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((u,v)=>u<v?-1:u>v?1:0);return [f(q[0],S),-f(-q[3],S)];}
function d(x,y){if(y[0]<=0n)throw Error("nonpositive denominator");return m(x,[S*S/y[1],-f(-S*S,y[0])]);}
const p=(...xs)=>xs.reduce(m,C(1)), q=x=>m(x,x), u=(n,x)=>m(C(n),x), one=C(1);
const low=x=>x[0]>0n?x[0]:0n, max=(a,b)=>a>b?a:b;
const interval=(i,n)=>[BigInt(i)*S/BigInt(n),-f(-BigInt(i+1)*S,BigInt(n))];
function certificate(nv,nk,Lmax){
 let sum=0n, uniform=0n;
 for(let j=0;j<2;j++)for(let i=0;i<Lmax*nv;i++){
  const v=interval(i,nv), V=q(v), N=d(V,C(4)), U=a(one,V);
  for(let g=0;g<nk;g++){
   const k=interval(g,nk), k2=q(k), F=a(one,p(k2,V));
   const w=j?d(p(v,k2,a(one,u(3,V))),p(F,U,U)):d(p(v,a(one,u(3,p(k2,V)))),p(U,F,F));
   const den=d(C(9),u(20,a(one,u(2,V)))); // (9/20)/(1+8 M^2)
   const simple=low(den);
   uniform+=f(low(w)*simple,S);
   const r=j?k:one, s=j?one:k, l=a(C(2),k), l2=q(l), Z=p(N,l2), D=p(l,a(one,Z));
   const Q=a(one,u(2,p(N,a(a(l2,p(a(r,s),l)),u(2,p(r,s))))));
   const Qs=a(a(u(6,l),u(2,a(r,s))),u(4,r));
   const Rfac=d(p(s,a(one,u(4,p(N,q(s))))),a(one,u(12,p(N,q(s)))));
   const R=d(b(p(Q,D),p(b(p(N,Qs,D),p(Q,a(one,u(3,Z)))),Rfac)),u(2,q(D)));
   const Rhi=R[1]>S?S:R[1], Rh=[Rhi,Rhi];
   if(Rhi<0n)throw Error("upper R <0");
   const E=j?b(d(C(5),C(6)),d(u(2,k2),C(13))):b(d(C(3),C(4)),d(k2,C(15)));
   const X=d(u(4,k),q(a(one,k)));
   const Np=p(N,q(a(one,k)));
   const Gangle=p(Rh,a(a(d(p(X,Rh),C(8)),d(u(3,q(p(X,Rh))),C(64))),d(u(13,p(X,Rh,X,Rh,X,Rh)),C(512))));
   const Ganchor=d([low(b(p(a(one,N),Rh),N)),low(b(p(a(one,N),Rh),N))],u(12,a(one,Np)));
   const sharp=low(a(a(b(E,Rh),Gangle),Ganchor));
   sum+=f(low(w)*max(simple,sharp),S);
  }
 }
 return [sum/BigInt(nv*nk),uniform/BigInt(nv*nk)];
}
const params=process.argv.slice(2).map(Number);
const [z,w]=certificate(...(params.length?params:[64,64,6]));
function fmt(x) {return (x/S).toString()+'.'+(x%S).toString().padStart(32,'0');}
console.log("normalized correction >",fmt(z),"and uniform-only >",fmt(w));
const pn=355n,pd=113n,sn=177246n,sd=100000n;
if(sn*sn*pd<=pn*sd*sd)throw Error("sqrt pi upper");
const cap=f(601n*pn*pn*S+3120n*pd*pd-1n,3120n*pd*pd)-f(361n*S,4680n);
const cap2=cap-z;if(cap2<=0n)throw Error("invalid cap");
const physical=-f(-cap2*pn*pn*sn,pd*pd*sd);
console.log("P+Q <",fmt(physical));
