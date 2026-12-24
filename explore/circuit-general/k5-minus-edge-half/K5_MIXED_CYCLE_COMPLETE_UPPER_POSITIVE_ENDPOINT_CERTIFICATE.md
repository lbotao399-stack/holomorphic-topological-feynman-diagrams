# Full upper with the positive angular endpoint and sharp anchor defect

The full exact mixed sum now satisfies \(P+Q<25.65374\), down from \(25.90685\). This uses the entire positive conditional angular support-endpoint function and two additional geometric deficits, with the same exact radial mass method. Both axial directions, angular collisions and infinite radial tails are included. No support proxy or compact-strip extrapolation is used.

Use \(A,B,c=(A+B)/2,\delta=(B-A)/2,\ L,k,X=4k/(1+k)^2,\ R=\mathbb E L,\ T_2=\mathbb E L^2\) as in the preceding complete upper certificate, and \(U=1-A^2/B^2\ge XL\). Let
\[
 g(U)=\frac{1-\sqrt{1-U}}{3+\sqrt{1-U}},\qquad
 g_3(u)=u/8+3u^2/64+13u^3/512 .
\]
Both \(g\) and \(g-g_3\) are nonnegative increasing convex on \([0,1]\): expand \(1-\sqrt{1-u}\) with nonnegative coefficients and then \(y/(4-y)\) with nonnegative coefficients. In particular the full endpoint function can be kept, not merely its first three terms. For directed evaluation use \(g(u)=u/[(1+\sqrt{1-u})(3+\sqrt{1-u})]\), with no subtractive singularity. Under tilt by \(L\), Jensen gives exact lower bounds on the whole angular deficit and its excess:
\[
 \mathbb E[L(g-g_3)(XL)]\ge R(g-g_3)(X T_2/R),\qquad
 \mathbb E[Lg(XL)^2]\ge Rg(X T_2/R)^2 .
\]
Both expressions are perspectives of nonnegative convex functions vanishing at zero. They increase in \(T_2,X\) and decrease in \(R\), so use directed lower \(T_2,X\) and upper \(R\). In particular extensive higher moment series are unnecessary.

## Two more deficits before axial expectation

**Quartic-root deficit.** In the angular beta frame,
\[
 \sqrt{(r+A)(r+B)}
 =\sqrt{(r+c)^2-\delta^2}
 \le (r+c)\bigl(1-\tfrac12 g(U)^2\bigr)
\]
since \(\delta/(B+c)=g(U)\) and \(r\le B\). This corrects an actual upper relaxation, not a new positive approximation to the physical amplitude.

**Largest-perimeter deficit.** Write \(S=\rho+\sigma,\ Z=x-y,\ C=\sqrt{1+S^2}\). One perimeter is at least \(C\), by the two-anchor argument. On \(|Z|\le1\),
\[
 \frac{C-B}{C+B}
 =\frac{1-Z^2}{(C+B)^2}
 \ge\frac{1-Z^2}{4C^2}\left(1+\frac{1-Z^2}{2C^2}\right).
\]
The latter uses \((C+B)^2\le2(C^2+B^2)\) and a one-step geometric expansion. The same previous angular Jensen comparison therefore has additive anchor loss \(h_0+h_1\), with \(h_0=(1-Z^2)_+/(12C^2)\), \(h_1=(1-Z^2)_+^2/(24C^4)\). If \(Z_+=\max(0,(1+M^2)R-M^2)\), then weighted Cauchy gives \(\mathbb E[Lh_1]\ge Z_+^2/(24C^4 R)\).

For clarity, combining the deficits preserves all previously counted losses. Let \(P_0=k^2L(1-L)\le1/4\), and \(G_0=g_3(XL)+h_0<3/10\). The pointwise angular upper is at most
\[
 \frac{L}{1+P_0}\,[1-G_0-(g-g_3)(XL)-h_1]\,[1-g(XL)^2/2].
\]
Every factor upper-bounds the corresponding nonnegative physical multiplier; the anchor difference came from a positive ratio comparison before taking the sum. Start with the previous upper from \(G_0,P_0\), which already credits the chord deficit \((14/25)k^2L^2(1-L)\). The new sqrt factor subtracts at least \((7/25)Lg(XL)^2\), since \((1-G_0)/(1+P_0)\ge (7/10)(4/5)\). The new endpoint and anchor terms each retain factor at least \(3/4\), since \((1-g^2/2)/(1+P_0)\ge (17/18)(4/5)>3/4\). Together with the exact rational axial \(R,T_2,D_1\) moments, these give three additional explicitly positive certified contributions to the radial correction. There is no double subtraction.

## Complete directed radial results

The standalone Node BigInt checker k5_mixed_cycle_complete_upper_positive_endpoint_certificate.cjs uses the prior exact radial rectangle/triangle masses and positive moment polynomials. Every \(v>16\) tail region retains the original globally integrated baseline, so no cutoff is assigned zero prematurely.

* On the **same 28,392 cells** as the previous certificate, the old \(25.90684118\) becomes \(25.86314455\). That change is due to the new endpoint/geometric bounds, not grid resolution.
* With 32 knots per successive octave (37,056 physical radial cells across both orders), the exact directed upper is \(25.65373170218947134182720808627403\), in about 16 seconds. Without the new endpoint/geometric terms on those same cells the upper is \(25.70533620754918037\), so structural sharpening remains visible at equal budget. The new full bracket is \(19.64618<P+Q<25.65374\).
* An adaptive comparator is separate: split the largest exact-mass times moment-range score, keeping all leaves and the same old tail treatment. It is useful for diagnosis but not used as the best certificate; k5_mixed_cycle_positive_endpoint_adaptive_comparator.cjs uses 21,998 evaluations, 12,253 leaves, and about 10 seconds, yielding only 26.048345265763322. Its starting coarse upper was 28.03475695541894. This moderate adaptive priority does not match the balanced radial mesh on this conditional bound. The gain at equal fine mesh is smaller than the gain of allocating more cells; neither point is hidden by the comparison.

Remaining uncertainty is still from integrations and envelope slack in the complete physical domain; none of the inequalities above imply an exact value or an arithmetic classification.

## Exact directed replay

### k5_mixed_cycle_complete_upper_positive_endpoint_certificate.cjs

```javascript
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
'use strict';
/* Node >= 12. No dependencies. Pure directed interval arithmetic. */
function getPolys(){
const C=n=>new Map([[0,BigInt(n)]]),X=new Map([[1,1n]]),Y=new Map([[32,1n]]);
function A(a,b){let r=new Map(a);for(const[k,v]of b){let x=(r.get(k)??0n)+v;if(x)r.set(k,x);else r.delete(k)}return r;}
const S=(a,b)=>A(a,new Map([...b].map(([k,v])=>[k,-v])));
function M(a,b){let r=new Map();for(const[i,x]of a)for(const[j,y]of b){let z=(r.get(i+j)??0n)+x*y;if(z)r.set(i+j,z);else r.delete(i+j)}return r;}
const P=(...a)=>a.reduce(M,C(1)),sq=x=>M(x,x);

const out={};for(let j=0;j<2;j++){
const r=j?X:C(1),s=j?C(1):X,l=A(C(2),X),N=Y,ll=sq(l),D=P(l,A(C(1),P(N,ll))),Ds=A(C(1),P(C(3),N,ll)),Dp=Ds;
const Q=A(C(1),P(C(2),N,A(A(ll,P(A(r,s),l)),P(C(2),r,s))));
const Qs=A(A(P(C(6),l),P(C(2),A(r,s))),P(C(4),r)),Qp=P(C(2),N,A(P(C(2),l),A(r,s)));
const L=A(C(1),P(C(12),N,sq(s))),W=P(s,A(C(1),P(C(4),N,sq(s))));
const T=S(P(Q,D,L),P(S(P(N,Qs,D),P(Q,Ds)),W));
const Tp=S(P(A(P(Qp,D),P(Q,Dp)),L),P(S(A(P(C(6),N,D),P(N,Qs,Dp)),A(P(Qp,Ds),P(Q,C(6),N,l))),W));
const U=S(P(A(T,Tp),D),P(C(2),T,Ds)),T2=S(P(C(2),T,D),U);
const H=A(P(C(3),A(A(ll,P(A(r,s),l)),P(C(2),r,s)),l),P(C(2),sq(s),A(l,P(C(3),r))));
const dl4=P(C(3),l,l,l,l), diff=S(P(C(2),H,D,D,L),P(T,dl4));
const eP=j?S(C(65),P(C(12),X,X)):S(C(45),P(C(4),X,X));
const eQ=j?C(78):C(60);
const EGap=S(P(eP,dl4),P(eQ,H));
out[j]=[T,U,T2,diff,EGap].map(P=>{const Z=new Map();for(const [l,c] of P){if(c<0n && (P===T||P===U||P===T2))throw Error("negative moment coefficient");const k=l%32,n=l>>5;if(!Z.has(n))Z.set(n,[]);Z.get(n).push([k,c]);}return [...Z].sort((a,b)=>a[0]-b[0]);});
}return out;
}

const pol=getPolys();
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}}
function root(a){if(a[0]<0n)throw Error('sqrt');return [isqrt(a[0]*S),isqrt(a[1]*S)+1n];}
function rat(n,d0){return d(C(n),C(d0));}
function at0(x){let z=C(0),u0=x,x2=q(x);for(let j=0;j<40;j++){z=a(z,d(u(j%2?-1:1,u0),C(2*j+1)));u0=p(u0,x2);}const h=d(u0,C(81))[1];return [z[0]-h,z[1]+h];}
const pi=b(u(16,at0(rat(1,5))),u(4,at0(rat(1,239))));
function atan(x){if(x[0]>=S)return b(d(pi,C(2)),atan0(d(one,x)));return atan0(x);}
function atan0(x){return u(2,at0(d(x,a(one,root(a(one,q(x)))))));}
function radii(n,oct){
 const vs=Array.from({length:2*n+1},(_,i)=>rat(i,2*n));
 for(let k=0;k<oct;k++)for(let i=1;i<=n;i++)vs.push(rat(2**k*(n+i),n));
 return vs;
}
function evalP(ii,K,N){
 const [kl,kh]=K,[nl,nh]=N;
 const kp=[one],np=[one];for(let j=1;j<=14;j++)kp.push(m(kp[j-1],K));for(let j=1;j<=4;j++)np.push(m(np[j-1],N));
 return pol[ii].map(row=>row.reduce((T,[ni,terms])=>a(T,m(terms.reduce((V,[ki,c])=>a(V,u(c,kp[ki])),C(0)),np[ni])),C(0)));
}
function massPre(v){
 const a0=atan(v),D=d(one,a(one,q(v))),h=d(D,C(2)),z=m(v,D);
 return {v,a0,B:b(u(2,a0),z),Z:b(v,a0),T0:b(b(d(q(pi),C(4)),q(a0)),h),C:v[0]===0n?C(0):u(-1,d(D,v)),T1:v[0]===0n?rat(1,2):a(m(b(v,a0),d(D,v)),h)};
}
function mass(L,H,M,N,j,diag){
 const prefix=j?m(b(H.C,L.C),M.Z):m(b(H.a0,L.a0),M.B);
 if(diag)return b(b(j?L.T1:L.T0,j?H.T1:H.T0),prefix);
 return j?m(b(H.C,L.C),b(N.Z,M.Z)):m(b(H.a0,L.a0),b(N.B,M.B));
}
function certificate(n,oct){
 const a0=radii(n,oct).map(massPre);
 let sum=0n, base=0n,prev=0n,ct=0;
 for(let j=0;j<2;j++)for(let i=0;i+1<a0.length;i++)for(let g=0;g<=i;g++){
   const aa=a0[i],bb=a0[i+1],cc=a0[g],dd=a0[g+1],K0=aa.v[0]===0n?[0n,S]:d([cc.v[0],dd.v[1]],[aa.v[0],bb.v[1]]);
   const V=[aa.v[0],bb.v[1]], N=d(q(V),C(4)), vv=mass(aa,bb,cc,dd,j,g===i);
   const k=g===i?(aa.v[0]===0n?[0n,S]:[K0[0],S]):[K0[0],min(K0[1],S)];
   const k2=q(k), r=j?k:one,s=j?one:k,l=a(C(2),k),Z=p(N,l,l),D=p(l,a(one,Z)), Ln=a(one,u(12,p(N,s,s)));
   const [T,U,T2,GG,EE]=evalP(j,k,N), R=d(T,u(2,p(D,D,Ln))), denom=u(4,p(D,D,D,Ln));
   const d1=d(U,denom), r2=d(T2,denom);
   const Rhi=min(R[1],S), Rh=[Rhi,Rhi],Rl=[low(R),low(R)];
   const E=j?b(rat(5,6),d(u(2,k2),C(13))):b(rat(3,4),d(k2,C(15)));
   const X=d(u(4,k),q(a(one,k)));
   const Np=p(N,q(a(one,k)));
   const oldA=p(Rh,a(a(d(p(X,Rh),C(8)),d(u(3,q(p(X,Rh))),C(64))),d(u(13,p(X,Rh,X,Rh,X,Rh)),C(512))));
   const oldB=d([low(b(p(a(one,N),Rh),N)),low(b(p(a(one,N),Rh),N))],u(12,a(one,Np)));
   const EGap=d(EE,p(C(j?78:60),C(3),l,l,l,l));
   const Diff=d(GG,p(C(6),l,l,l,l,D,D,Ln));
   const baseGap=[low(EGap)+low(Diff),low(EGap)+low(Diff)];
   const old=a(a(b(E,Rh),oldA),oldB);
   const LL=max(low(r2),low(q(Rl))),T2lo=[LL,LL],T3=d(q(T2lo),Rh),T4=d(p(T2lo,T2lo,T2lo),q(Rh));
   const newA=a(a(d(p(X,T2lo),C(8)),d(u(3,p(X,X,T3)),C(64))),d(u(13,p(X,X,X,T4)),C(512)));
   const ac=low(b(p(a(one,N),Rl),N)),newB=d([ac,ac],u(12,a(one,Np)));
   const dl=low(d1),addLoss=d(u(14,p(k2,[dl,dl],[dl,dl])),u(25,b(one,Rl)));
   const imp=a(a(a(baseGap,newA),newB),addLoss);
   const t0=low(d(p(X,T2lo),Rh)),t=[t0,t0], rt=root(b(one,t));
   const gt=d(t,p(a(one,rt),a(C(3),rt)));
   const poly=a(a(d(t,C(8)),d(u(3,q(t)),C(64))),d(u(13,p(t,t,t)),C(512)));
   const extraEnd=d(u(3,p(Rh,b(gt,poly))),C(4));
   const extraSqrt=d(u(7,p(Rh,gt,gt)),C(25));
   const extraAnchor=d(p([ac,ac],[ac,ac]),u(32,p(a(one,Np),a(one,Np),Rh)));
   const enh=a(a(a(imp,extraSqrt),extraAnchor),extraEnd);
   const better=a(a(baseGap,newA),newB);
   const simple=d(C(9),u(20,a(one,u(8,N))));
   const o=max(max(low(simple),low(old)),low(better)),n1=max(o,low(imp)),n0=max(n1,low(enh));
   sum+=f(low(vv)*n0,S);base+=f(low(vv)*o,S);prev+=f(low(vv)*n1,S);ct++;
 }
 return [sum,base,ct,prev];
}
const min=(a,b)=>a<b?a:b;
const n0=process.argv[2]?Number(process.argv[2]):32,oct=process.argv[3]?Number(process.argv[3]):4;
if(n0<2||n0>40||oct<1||oct>5)throw Error("bounded test");
const st=Date.now(),[z,b0,ct,p0]=certificate(n0,oct);
function fmt2(x){return (x/S).toString()+'.'+(x%S).toString().padStart(32,'0');}
const pn=355n,pd=113n,sn=177246n,sd=100000n;
if(sn*sn*pd<=pn*sd*sd)throw Error("sqrt pi upper");
const cap=f(601n*pn*pn*S+3120n*pd*pd-1n,3120n*pd*pd)-f(361n*S,4680n);
function physical(q){return -f(-(cap-q)*pn*pn*sn,pd*pd*sd);}
console.log(JSON.stringify({n0,oct,cells:ct,correction:fmt2(z),oldCorrectionSameMesh:fmt2(b0),upper:fmt2(physical(z)),oldUpperSameMesh:fmt2(physical(b0)),previousRichUpperSameMesh:fmt2(physical(p0)),ms:Date.now()-st}));
```
