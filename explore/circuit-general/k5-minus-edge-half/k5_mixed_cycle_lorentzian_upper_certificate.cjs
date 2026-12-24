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
console.log(JSON.stringify(lorentzianProof()));
