# Rational angular conic, genuine signed radial logarithm, and fixed-projection endpoint obstruction

Scope: the exact two-master radial representation at the physical star (02,12,23) in unsplit W6. This proves that its common square root can be rationalized jointly for the first angular integration at fixed β, but in one pinned nondegenerate outside fixture the two resulting angular endpoint fields cannot be simultaneously rationalized in β. The endpoint statement is about this projection/representation, not necessity of elliptic functions or a claim about the final MZV value.

## A rational conic for both radial masters

Let star resistances be λ(α,β,γ) with α+β+γ=1. Before rank-one deletion the Kirchhoff quadratic is
q(λ)=C+Bλ+Aλ²,  A=S(αβ+αγ+βγ),
where C=U at the three arms shorted, S is the Kirchhoff polynomial of the outside graph after deleting isolated vertex 2, and B is linear in the angles. Work over the rational outside field K. Choose signs on the three cycle columns to give v₃=−v₁−v₂; sign changes do not change the rank-one matrices. Let G be the 2×2 Gram matrix of v₁,v₂ under M₀⁻¹ (M₀ is the positive cycle matrix when all three arms have zero resistance). The rank-two update on its image is represented, with the same two eigenvalues, by W G where
W=[[α+γ,γ],[γ,β+γ]].
The discriminant Δ=B²−4AC is C² times the square of the difference of these eigenvalues. Over real angles the similarity to G^(1/2)WG^(1/2) shows the homogeneous Δ is a rank-two quadratic (sum of squares of the two traceless components). Its unique projective node is rational over K: W is proportional to G⁻¹. The normalization imposes W₁₁+W₂₂−W₁₂=1, which does not vanish on positive definite G⁻¹, so (α*,β*,γ*) is a finite rational point on the affine angular plane. It need not be assumed physical for arbitrary outside parameters.

Write α−α*=X, β−β*=Y and Δ=uX²+2vXY+wY². At fixed β≠β*, set h=X/Y and k=s/Y, where s=√Δ. Then k²=u h²+2v h+w is a **fixed conic over K**, independent of β. It has a rational point (h₀,k₀) supplied by any simplex vertex with β≠β*, since A=0 there and s=±B. The rational line parameter T gives
h−h₀=2(u h₀+v−k₀T)/(T²−u),  k=k₀+T(h−h₀).
Thus α=α*+(β−β*)h(T) and s=(β−β*)k(T) jointly rationalize the two λ poles (−B±s)/(2A), their residues, their logarithm argument and the angular Jacobian (β−β*)h'(T) in the first angular direction. This is one joint change for both J₀,J₁ and their exact signed combination; no need to rationalize different radicals separately.

On the physical simplex use whichever real T intervals obey 0<α<1−β and s≥0 (i.e. k has the proper sign of β−β*); tangent/∞ parameter patches can be split. The slice β=β* has measure zero, and any interior repeated-root point is evaluated by the continuous radial beta limit. On compact subsets of either open simplex side with two arms positive, A>0, C>0 and the radial fibre (or its forced normal coefficient below) converges uniformly, because the degree bound gives an integrable uniform large-λ power. At a simplex vertex A=0 and no separate uniform bound on the radial masters is claimed; the exact combined positive density and Tonelli supply the original improper angular endpoint interpretation. No division by Δ is needed for the physical radial recurrence.

## Actual signed radial logarithm does not cancel in the original angular field

The full rational radial integrand decays at least as λ^-4. Its two finite pole residues are conjugate and sum to zero; the radial endpoint consequently has form R+L log((B+s)/(B−s)), up to orientation, with R rational over the angular field and L anti-invariant under s→−s. R comes from higher partial-fraction poles. The exact signed radial replay in period_w6_signed_radial_ibp_and_dimension_shift.md has a nonzero such coefficient at one nondegenerate interior point, so L is not identically zero.

At the pinned outside fixture all other resistances one except t06=2, Δ is nonsquare in the original rational angular field (its rank-two quadratic has two distinct complex linear factors). Around a generic smooth complex point of A=0 with B≠0, choose s≈B, so B−s~2AC/B and the logarithm has nontrivial monodromy proportional to log A. The radial endpoint monodromy is therefore a nonzero germ 2πi L, which is not in the rational angular field because it is anti-invariant. A rational function plus a finite sum of rational coefficients times logs of rational functions could have only rational monodromy coefficients in these coordinates. Therefore the algebraic logarithm cannot just be dropped or replaced by such rational-letter logs *without* a change of angular coordinates. This allows analyticity at Δ=0 and gives no claimed arithmetic obstruction.

## Explicit separate endpoint fields of the fixed-β rationalized projection

At the pinned fixture,
C=34, B=103α+52β+55γ, A=84(αβ+αγ+βγ).
The symmetric discriminant matrix in (α,β,γ) is
```
10609  -356   -47
 -356  2704 -2852
  -47 -2852  3025
```
with rational normalized node (2,53,50)/105. In affine X,Y, Δ=13728X²+11136XY+11433Y². The vertex (0,0,1) supplies h₀=2/53,k₀=−5775/53 in the explicit conic parametrization.

The exact interval endpoints 0≤α≤1−β have lifted radicals
Q₀(β)=3025−11754β+11433β² at α=0,
Q₁(β)=10609−21930β+14025β² at γ=0.
Their discriminants are −182784 and −114240000, and they are nonproportional real quadratics. Thus the product has four distinct simple complex roots. Any nonconstant change of one remaining parameter that rationalizes **both** endpoint functions must also rationalize sqrt(Q₀Q₁), a smooth genus-one double cover of the β-line. Riemann–Hurwitz excludes a nonconstant rational parametrization by P¹. This proves a rigorous obstruction to simultaneous rationalization of the two literal endpoints **in this fixed-β projection**; it does not rule out an alternate projection, a change of integration order, or cancellation of endpoint contributions after taking angular primitives. In particular it does not contradict the direct W6 unramified MZV order.

The boundary radicals are not fictitious poles of an absent radial numerator. At α=0 the actual F has a mandatory α factor (the queried pair of the second wedge completes a triangle with spoke02). The normalized leading radial boundary germ is F²/α², not the zero value. At β=1/2, q has (C,B,A)=(34,107/2,21), poles (−4/3,−17/14), and that full leading signed germ has nonzero log coefficient 414268904817752869473283945118208/298023223876953125 with log argument 51/56. At γ=0 no forced zero occurs in the actual test; at β=1/10, q has (C,B,A)=(34,979/10,189/25), poles (−340/27,−5/14), log argument 27/952 and nonzero exact coefficient obtained by the checker. These are nonzero replays of the actual six-factor signed numerator, not evidence that the resulting angular **primitive** forces the same radical. The corresponding weight-one boundary readouts are generically nontrivial in their own quadratic fields (same monodromy argument at a zero of A along the side).

Exact independent signed boundary residue checker (standalone JavaScript set text=console.log):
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

const pairs=[[6,1],[7,2],[10,4],[11,5],[8,9]], epA={1:[Z,O],6:[F(1,2)],7:[F(1,2),F(-1)]},epB={1:[F(9,10),F(-1)],6:[F(1,10)],7:[Z,O]};
function pp1(A,B){let C=Array(A.length+B.length-1).fill(Z);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=add(C[i+j],mul(A[i],B[j]));return C;}
const key=(l,t)=>64*l+t;
function forest(ef,Q,ep){let R=new Map();
for(let S of choose(idx.filter(x=>!ef.includes(x)),6-ef.length)){let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;let b=Q?a*idet([...V,...Q]):1;if(!b)continue;
 let k=0,P=[F(b)];for(let e of idx)if(!S.includes(e)&&!ef.includes(e)){if(ep[e]){k++;P=pp1(P,ep[e]);}else if(e===5)P=P.map(z=>mul(F(2),z));}
 P.forEach((v,j)=>{if(v[0])R.set(key(k,j),add(R.get(key(k,j))??Z,v));});}
return [...R].filter(([,v])=>v[0]);}
function mulZ(A,B){let C=new Map();for(let [i,a]of A)for(let [j,b]of B)C.set(i+j,add(C.get(i+j)??Z,mul(a,b)));return [...C].filter(([,v])=>v[0]);}
function bi(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;}
function run(ep,rootDelta){let q=forest([],null,ep), Q=[0,1,2].map(j=>q.find(([k])=>k===64*j)?.[1]??Z),[c,b,a]=Q;
if(sub(sub(pow(b,2),mul(F(4),mul(a,c))),pow(rootDelta,2))[0])throw Error('radical');
let ra=div(sub(mul(F(-1),b),rootDelta),mul(F(2),a)),rb=div(add(mul(F(-1),b),rootDelta),mul(F(2),a));
let Fs=[...pairs.map(ef=>forest(ef,[SP,SM],ep)),forest([3],[SP],ep)].reduce(mulZ),min=Math.min(...Fs.map(([k])=>k%64));
let F0=Array(12).fill(Z);for(let [k,v] of Fs)if(k%64===min)F0[Math.floor(k/64)]=v;
let W=[Z,Z,...pp1(F0,F0)].map(z=>div(z,F(11)));
function res(u,v){let C=Array.from({length:14},(_,j)=>W.slice(j).reduce((s,w,n)=>add(s,mul(w,mul(F(bi(j+n,j)),pow(u,n)))),Z));
let h=sub(u,v), RR=Array.from({length:14},(_,j)=>mul(F((j%2?-1n:1n)*bi(13+j,j)),pow(div(O,h),j)));
return div(pp1(C,RR)[13],pow(mul(a,h),14));}
let l=res(ra,rb),m=res(rb,ra);if(add(l,m)[0]||!l[0])throw Error('log nonzero/sum');
return {valuation:min,Q:Q.map(z=>z.join('/')),root:[ra,rb].map(z=>z.join('/')),logCoefficient:l.join('/'),arg:div(rb,ra).join('/'),Fdegree:Math.max(...Fs.filter(([k])=>k%64===min).map(([k])=>Math.floor(k/64)))};}
text([run(epA,F(5,2)),run(epB,F(185,2))]);
```
