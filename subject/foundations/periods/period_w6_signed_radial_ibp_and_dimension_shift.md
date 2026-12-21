# Two-master star-radial IBP and a safe conditional dimension shift for signed W6

Scope: exact local master reduction of the **actual signed** six-factor W6 scalar-companion aggregate on the three edges incident to rim vertex 2. The angular and all other outside integrations remain. No global separated dimension-shifted companion with a discriminant denominator is asserted to converge. The originally convergent aggregate is retained throughout.

## Positive radial quadratic and upper exponent from the actual forest support

Put (t02,t12,t23)=λ(α,β,γ) with strictly positive α,β,γ and α+β+γ=1; the affine Jacobian is λ². Keep every other resistance fixed positive, including the physical gauge t01=1 and r=t04. The Kirchhoff polynomial is q(λ)=C+Bλ+Aλ² with A,B,C>0. The three varied arms form a tree, so the cycle matrix at λ=0 is positive definite (no nonzero cycle flow is supported on them alone). The λ-update is positive semidefinite of rank two: the three incidence cycle columns have the single star cut relation, and the polynomial has positive quadratic term because removing two arms retains a spanning tree. Consequently q=C(1+ℓ₁λ)(1+ℓ₂λ) with ℓ₁,ℓ₂>0; Δ=B²−4AC=C²(ℓ₁−ℓ₂)²≥0.

The exact six-factor numerator F=U⁶R uses at most two of the three arms in each cotree monomial. Its particular (12,02) wedge numerator excludes both of its queried edges, leaving at most one star arm in each monomial. Therefore deg_λ F≤11, not twelve. The entire signed radial density, including the gauge factor, is a linear combination of J_n^(14) with 2≤n≤24:
I_fibre=(r/11) Σ_(j=0)^22 k_j J_(j+2)^(14), k_j=[λ^j]F(λ)²,
J_n^(s)=∫_0^∞ λ^n/q(λ)^s dλ.
Each displayed radial monomial converges separately. No term of F² is dropped, and its signs are kept.

## Same-dimension radial IBP: only two master moments

Integrate d(λ^(n+1)/q^13) over the positive ray. Its zero-end boundary vanishes for n≥0, and its infinity boundary vanishes as λ^(n−25) whenever 0≤n≤22 (the range required). This gives
**(n+1)C J_n^(14)+(n−12)B J_(n+1)^(14)+(n−25)A J_(n+2)^(14)=0.**
Thus all of the actual signed fibre reduces to two scalar moments J_0^(14),J_1^(14), with rational functions of A,B,C multiplying its signed coefficients. The recurrence has no discriminant denominator: its only divisions are by A and the positive integers 25−n. It is also valid at repeated radial roots. It removes the radial variable exactly before any further angular work; it does not identify two global graph master periods.

## Genuine conditional D=28→26 identity, with all endpoints safe

For each 2≤n≤24, use q'^2−4Aq=Δ and integrate d(λ^n q'/q^13); its zero-end and infinity limits both vanish (infinity exponent n−25<0). The identity is
**Δ J_n^(14)=[nB J_(n−1)^(13)+(2n−50)A J_n^(13)]/13.**
Every resulting J^(13) in this range converges: near infinity its worst exponent is 24−26=−2; near zero all powers are nonnegative. Exponent 13 corresponds to the D=26 radial moment, so this is a true reducing dimension shift at a fixed outside/base with Δ≠0, not a formal replacement across divergent radial terms. If Δ=0, evaluate the grouped fibre by the nonsingular first recurrence or the exact beta formula
J_n^(s)=C^(-s)ℓ^(-n−1) B(n+1,2s−n−1) for q=C(1+ℓλ)².
The combined divided-difference formula extends continuously at Δ=0, but **separately integrating split 1/Δ companion terms over angular variables is not authorized by these identities and may introduce divergences**. No such split is used.

## Exact nontrivial signed test and independent direct replay

Choose angular arms (2/7,3/7,2/7), all other resistances one except t06=2. The exact forest/tree construction gives
q=34+(472/7)λ+(192/7)λ²=(192/7)(λ+7/4)(λ+17/24), Δ=40000/49.
The respective radial degrees of the physical five wedge factors and final plus current are (1,2,2,2,2,2); the signed F has degree eleven. The two exact scalar-master coefficients including r/11 are
1843745218427049919542592516539421/18600300868729653417738240
and 2800253605784522021750332227103/284649666072380241346560.
An independent exact rational partial-fraction replay integrates the full λ²F²/q¹⁴ directly without the recurrence and matches both rational and logarithmic components of the two-master result. The exact endpoint is
```
439236055066957395387479195390340792782526410443825523/
220339262100948642883300781250000000000000000000000000000
+ [46242497642364451265212768718961704313/
   20980834960937500000000000000000000000000000000] log(17/42).
```
Its rigorous outward interval, including the signed endpoint cancellation, is **[13557992150366350142,13557992150366350143]/10^34**. Separately all 23 conditional dimension-shift identities for n=2,…,24 agree componentwise in exact rational/log partial fractions, so the test does not use the IBP identity to verify itself. This is one full radial fibre, not the remaining two-angle star integral or any whole-period estimate.

Exact forest, recurrence, direct partial fractions and dimension-shift verifier (standalone JS set text=console.log):
```javascript

const gg=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gg(a,b);return [a/g,b/g]};
const Z=F(0),O=F(1),B=(x,y)=>x[0]*y[1]<y[0]*x[1],add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>F(x[0]**BigInt(n),x[1]**BigInt(n));

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const C=Array.from({length:6},(_,i)=>E.map((_,j)=>j===6+i||j===i?1:j===(i+1)%6?-1:0)); // spokes rows from hub around rim and back
const sp=[-16,1,2,3,5,3,2],sm=[-1,0,0,0,1,0,0];
const t=E.map((_,j)=>F(j===5?2:1)); // t06=2, others fixed 1 except x=t02
function det(M){let d=O;for(let i=0;i<M.length;i++){let j=i;while(j<M.length&&!M[j][i][0])j++;if(j===M.length)return Z;if(j!==i){[M[j],M[i]]=[M[i],M[j]];d=mul(d,F(-1));}let q=M[i][i];d=mul(d,q);for(let j=i+1;j<M.length;j++)if(M[j][i][0]){let q1=div(M[j][i],q);for(let k=i+1;k<M.length;k++)M[j][k]=sub(M[j][k],mul(q1,M[i][k]));}}return d;}
function U(x){t[1]=x;return det(C.map(a=>C.map(b=>t.reduce((s,r,k)=>add(s,mul(r,F(a[k]*b[k]))),Z))));}
let AA=U(Z),BB=sub(U(O),AA);
function R(x){t[1]=x;let G=Array.from({length:6},()=>Array(8).fill(Z));
for(let j=0;j<E.length;j++){let [a,b]=E[j],d=div(O,t[j]);for(let[u,l]of [[a,1],[b,-1]])if(u)for(let[v,k]of [[a,1],[b,-1]])if(v)G[u-1][v-1]=add(G[u-1][v-1],mul(d,F(l*k)));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i){let a=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(a,G[i][k]));}}
let P=[[Z,Z],...G.map(a=>a.slice(6))], Y=E.map(([i,j],k)=>[0,1].map(s=>div(sub(P[i][s],P[j][s]),t[k])));
return det([0,1].flatMap(s=>C.map(r=>[...r.slice(1).map((c,j)=>mul(F(c),Y[j+1][s])),s?F(r[3]):Z])));
}
function val(th){let x=div(mul(AA,th),mul(BB,sub(O,th)));return div(R(x),sub(O,th));}

const vv=[1,2,3,4,5,6],vvs=E.map(([a,b])=>vv.map(x=>Number(x===a)-Number(x===b))), SP=sp.slice(1),SM=sm.slice(1), idx=E.map((_,j)=>j);
const choose=(A,n)=>n?A.flatMap((a,j)=>choose(A.slice(j+1),n-1).map(B=>[a,...B])):[[]];
function idet(A){let z=0;function d(j,m,p,s){if(j===A.length){z+=p*s;return;}for(let k=0;k<A.length;k++)if(!(m>>k&1)&&A[j][k]){let n=0;for(let q=k+1;q<A.length;q++)n+=m>>q&1;d(j+1,m|(1<<k),p*A[j][k],n%2?-s:s);}}d(0,0,1,1);return z;}

const ez={1:F(2,7),6:F(3,7),7:F(2,7)},r=O;
function polyM(A,B){let R=Array(A.length+B.length-1).fill(Z);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)R[i+j]=add(R[i+j],mul(A[i],B[j]));while(R.length>1&&!R.at(-1)[0])R.pop();return R;}
function forest(ef,Q){let R=Array(6).fill(Z);
for(let S of choose(idx.filter(x=>!ef.includes(x)),6-ef.length)){let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;let b=Q?a*idet([...V,...Q]):1;if(!b)continue;
 let s=F(b),k=0;for(let j of idx)if(!S.includes(j)&&!ef.includes(j)){if(ez[j]){s=mul(s,ez[j]);k++;}else if(j===5)s=mul(F(2),s);}
 R[k]=add(R[k],s);
}while(R.length>1&&!R.at(-1)[0])R.pop();return R;}
let Fs=[[6,1],[7,2],[10,4],[11,5],[8,9]].map(ef=>forest(ef,[SP,SM]));Fs.push(forest([3],[SP]));
let F0=Fs.reduce(polyM),Q=forest([],null),[c0,b0,a0]=Q,
 K=polyM(F0,F0),delta=sub(pow(b0,2),mul(F(4),mul(c0,a0)));
let Rec=[[O,Z],[Z,O]];
for(let n=0;n<23;n++){let [a,b]=Rec[n], [c,d]=Rec[n+1];let r=(u,v)=>div(add(mul(F(n+1),mul(c0,u)),mul(F(n-12),mul(b0,v))),mul(F(25-n),a0));Rec.push([r(a,c),r(b,d)]);}
let coeff=K.reduce(([a,b],w,j)=>[add(a,mul(w,Rec[j+2][0])),add(b,mul(w,Rec[j+2][1]))],[Z,Z]).map(a=>div(a,F(11)));

let ra=F(-7,4),rb=F(-17,24);
if(add(mul(a0,add(ra,rb)),b0)[0]||sub(mul(a0,mul(ra,rb)),c0)[0])throw Error('roots');
function PV(P,a,b,k){let h=sub(a,b),q=div(O,h),Co=Array.from({length:k},(_,j)=>P.slice(j).reduce((s,w,n)=>add(s,mul(w,mul(F(bi(n+j,j)),pow(a,n)))),Z));
 let T=Array.from({length:k},(_,j)=>mul(F((j%2?-1n:1n)*bi(k+j-1,j)),pow(q,j)));
 let scale=pow(mul(h,a0),k);return polyM(Co,T).slice(0,k).map(u=>div(u,scale)).reverse();}
function bi(n,k){let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n+1-i)/BigInt(i);return z;}
function int(P,k){let A=PV(P,ra,rb,k),B=PV(P,rb,ra,k);if(add(A[0],B[0])[0])throw Error('infinite residue');
 let q=Z;for(let [r,V] of [[ra,A],[rb,B]])for(let h=2;h<=k;h++)q=add(q,mul(V[h-1],div(O,mul(F(h-1),pow(mul(F(-1),r),h-1)))));return[q,A[0]];}
const mon=n=>Array(n).fill(Z).concat([O]),M0=int(mon(0),14),M1=int(mon(1),14),direct=int([Z,Z,...K].map(v=>div(v,F(11))),14);
const reduced=[0,1].map(j=>add(mul(coeff[0],M0[j]),mul(coeff[1],M1[j])));
if(reduced.some((v,j)=>v.join('/')!==direct[j].join('/')))throw Error('IBP mismatch');
let dtests=[];
for(let n=2;n<=24;n++){let H=int(mon(n),14),G=int(mon(n-1),13),K0=int(mon(n),13);let D=H.map((v,j)=>sub(mul(v,delta),div(add(mul(F(n),mul(b0,G[j])),mul(F(2*n-50),mul(a0,K0[j]))),F(13))));
dtests.push(D.every(v=>!v[0]));}
let z=div(sub(div(rb,ra),O),add(div(rb,ra),O)),L=Z;for(let k=0;k<95;k++)L=add(L,mul(F(2,2*k+1),pow(z,2*k+1)));let ze=mul(z,F(-1)),err=div(mul(F(2,191),pow(ze,191)),sub(O,pow(ze,2)));
let lo=add(direct[0],mul(direct[1],L)),hi=add(direct[0],mul(direct[1],sub(L,err)));
if(direct[1][0]>0n)[lo,hi]=[hi,lo];
let sc=10n**34n;
text({coeff:coeff.map(v=>v.join('/')),masters:[M0,M1].map(Q=>Q.map(v=>v.join('/'))),direct:direct.map(v=>v.join('/')),exact:reduced.every((v,j)=>v.join('/')===direct[j].join('/')),shift:dtests.every(Boolean),numeric:[(lo[0]*sc/lo[1]).toString(),((hi[0]*sc+hi[1]-1n)/hi[1]).toString()],scale:String(sc)});

```
