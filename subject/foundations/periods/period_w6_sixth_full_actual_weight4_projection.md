# Actual full sixth fixed W6 endpoint: nonzero formal weight-four projection on the pinned slice

> **Direct cross-check reconciled (2026-12-21).** The temporary discrepancy came from a missing multiplicity in the independent sixth-specialization adapter. Restoring it exactly reproduces the original complete sixth projection. See [the reconciled moving-letter replay and the independent seventh projection](period_w6_sixth_replacement_and_seventh_fixed_word_projection.md). The rational forest residues were unaffected.

This concerns the complete signed six-variable slice x=t02, y=t12, z=t23, t=t03, u=t34, v=t04, with t01=1 and remaining fixed resistances one except t06=2. It does not evaluate the last five variables, establish numerical independence of constants, or identify an arithmetic zeta channel. Exact paired G3 proof and modular residue solver: period_w6_sixth_actual_paired_G3_projection.md.

## Only three paired top sixth kernels remain

For fixed v the exact completed fourth endpoint has top weight-two functions Φ₁,Φ₂,Φ₃, with the full log-product terms kept, as in period_w6_fixed_fifth_endpoint_weight3_cobracket.md. Rational u decompositions give the four previously proved simple channels (G1,b),(G2,g),(G3,b),(G3,g). The G3 residues pair by opposite signs (see companion note). All remaining contributions at the fixed fifth endpoint have weight at most two; integrating v can raise weight by at most one.

Let S₁(v)=Res at u:b=0 of the G1 t-residue form and S₂(v)=Res at u:g=0 of the G2 t-residue form, and let ρ(v) denote the corresponding G3g form. All three functions have only possible finite v-poles v=0 or d=20+12v=0. For G1 the W=−ht Laurent residue uses only t,T=L and scalar h,d after substituting (KW+htJ)|_(W=−ht)=−h²t². No division by K at its own root is involved; extraction is at W=−ht. For G2 at W=−J it uses J,T and scalars h,d; in T,G=g coordinates J=(hG+jT)/d, with expansion about T=0 and then G=0. For G1 the second expansion is at B=G+h=0 with t=(T−B)/d. These exact local substitutions and the two affine Jacobians introduce no new scalar divisors.

All three are O(v^-3) as v→∞. Scale T,G,W,V by v and keep x fixed. Then x,y,z,t,u stay of order one under the associated rational substitutions, the five-resistance Jacobian has order v^0, U=v times a polynomial with nonzero normalized leading part, r=v, and each forest factor is affine in v with the Y04 factor independent of v, so F² has order ≤v^10. This gives v^(1+10−14). Explicitly t=(T−G−h)/d, u=(G−18v)/d, J=(hG+jT)/d, (T U=−W²+(W+ht)V+xTV). The normalized scalar units in the nested residues remain nonzero: d/v→12, h/v→2; for G1 the evaluated W denominator is −(h/v)²t², t=(T/v−B/v)/(d/v), and for G2 the J/v expansion has linear G/v coefficient h/d→1/6. Thus the normalized collision coordinates are formal variables, not vanishing outside scalar units. This is a valuation of exact Laurent coefficients, not an inference from convergence of the complex fibre.

The finite simple residues in v therefore pair oppositely for each form. Rational exact parts lower weight by one under IBP, so the complete sixth top part is −R₁H₁−R₂H₂−RHΔ, with R₁=Res_(v=0)S₁, R₂=Res_(v=0)S₂, R=Res_(v=0)ρ. The kernels are H_i=∫_(∞)^3 K_i(η)dlog(η+9/10), where
- K₁(η)=∫_(ξ=9)^∞ Φ₁ dlog(ξ+1), Φ₁=Li₂(−1/D),
- K₂(η)=∫_(ξ=9)^∞ Φ₂ dlog ξ, with D=(1+η)ξ+η and
  Φ₂=−Li₂(ξ²/[(ξ+1)(ξ+η)])−Li₂(1/[(ξ+1)(1+η)])+Li₂(ξ/(ξ+η))+Li₂(1/(1+η))−Li₂(ξ/D)−log[(1+η)(ξ+η)/D]log[η(ξ+1)/D],
- KΔ is the ordinary paired kernel of the companion note.
Their positive ξ-ray integrals converge: Φ₁ decays, and for Φ₂ the limiting ±ζ₂ and ±Li₂(1/(1+η)) cancel, with remainder O((1+log ξ)/ξ). Thus no η-dependent tangent term from a cutoff convention is introduced at infinity. η=3 is the actual physical endpoint, not a letter of K_i themselves.

## Full fixed-endpoint projection isolates the actual G3 pair

For each unit H let ℓ=−9/10. The outer log13 component of δ_(3,1) is K(3)−K(ℓ)−J, with J from the first internal monodromy cut (as in the companion note). The pair (3,ℓ) is the unique supporting finite sixth letter pair for prime13; terms retaining a strictly interior letter in the flipped cut have decomposable weight-three factor. Compute the further δ_(2,1) wedge coordinate **(3∧13)⊗5** of the three weight-three terms. Results for (K(3),K(ℓ),J; difference) are:
```
H1 : ( 0, 0, 0;  0)
H2 : ( 0, 0, 0;  0)
HΔ : (-4, 0, 1; -5)
```
All logarithmic slots here are valuations on rational letters; no assumption of rational independence of analytic values is made.

Here is the monodromy derivation for the two new competitors. Put κ=9, q=κ/ξ, s=−κ(1+η)/η. Across ℓ the only moving branch that meets the initial endpoint is D=0, and the interval carrying the local quotient is ξ∈[κ,−η/(1+η)], i.e. q from 1 to s. The outer differential on the quotient is dlog(s−1)−dlog(s+κ); s at the final η=3 is −12.

For Φ₁ the local quotient is log(−1/D). In q, modulo torsion, it is log(−1/η)+log q−log(q−s), paired with dlog(q+κ)−dlog q. For the first term of the measure, substitute r=(q+κ)/(s+κ), r₀=(κ+1)/(s+κ) to integrate the moving log. Boundary constants combine to a constant product; the q-varying terms are I(1;0,−κ;s)−Li₂(r₀). For the −dlog q term the inversion identity for Li₂(1/s) gives −Li₂(s)−log(κ+s)log s modulo constant products. Adding the two terms cancels the (0,−κ) word, and the remaining weight-two chronological words based at 1 are
(1,−9):−1, (−9,−9):1, (1,0):1, (−9,0):−1.

For Φ₂ all D cuts, including the displayed log product, are needed. The two initial negative Li₂ terms have complements D/[(ξ+1)(ξ+η)] and D/[(ξ+1)(1+η)], so their contributions to the monodromy are respectively log(ξ²/[(ξ+1)(ξ+η)]) and log(1/[(ξ+1)(1+η)]). The remaining D-dependent negative Li₂(ξ/D) and the product contribute together −log(−D)+log[(1+η)(ξ+η)η(ξ+1)]−log ξ, using inversion before taking the local quotient. The two remaining dilogs have no local branch at ℓ. Summing gives log[−η ξ/(D(ξ+1))] modulo torsion. In q this is log κ+log q−log(q−s)−log(q+κ), integrated against −dlog q. Since ∫_(1)^s log(q−s)dlog q=log(−s)log s−ζ₂+Li₂(1/s), and Li₂ inversion cancels the log²s, the result modulo constant products is −Li₂(s)−Li₂(−s/κ). Its words are (1,0):1 and (−9,0):1. These are appended with outer letter 1 or −9 to compute J. Local continuation choices differing by torsion and constant periods only alter product/lower components of the projected symbol.

It follows that the full actual six-variable slice has projected weight-four coefficient **5R**, with **R=37355 mod 65521** from the independently checked 22-cut forest interpolation. Consequently **5R=55733 mod 65521**, nonzero over the rationals. This is at the completed sixth fixed endpoint, not merely a variable-cutoff symbol. The use of formal rational-letter coproducts does not imply numerical independence or a nonzero weight-four projection after the additional five physical integrations.

## Replay

Use the HΔ word checker and the actual residue solver in period_w6_sixth_actual_paired_G3_projection.md. For the H1 and H2 replay below, set text=console.log and read row "3,13|5"; a missing row is [0,0,0,0].

H1:
```javascript


const ab=x=>x<0n?-x:x,g=(a,b)=>b?g(b,a%b):ab(a), f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=g(a,b);return[a/d,b/d]},add=([a,b],[c,d])=>f(a*d+c*b,b*d),sub=([a,b],[c,d])=>f(a*d-c*b,b*d),div=([a,b],[c,d])=>f(a*d,b*c);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], zero=f(0),one=f(1), nb=f(-9),nf=f(-18,19),nc=f(-189,19);
function vp([a,b]){let V=new Map();for(let [k,s] of [[a,1],[b,-1]]){
 let n=ab(k);if(!n)throw Error('zero factor');for(let p=2n;p*p<=n;p++)while(n%p===0n){V.set(Number(p),(V.get(Number(p))??0)+s);n/=p;}
 if(n>1n)V.set(Number(n),(V.get(Number(n))??0)+s);}
 return [...V].filter(([,e])=>e);}
function H(x){let B=new Map();if(!x[1]||eq(x,zero)||eq(x,one))return B;
 for(let [p,a] of vp(sub(one,x)))for(let [q,b]of vp(x))if(p!==q){let L=p<q?[p,q]:[q,p],k=L.join(',');B.set(k,(B.get(k)??0)+(p<q?-1:1)*a*b);}return B;}
function two(A,u,v,B){if(eq(A,B)||eq(u,v))return new Map();
 let P=H(div(sub(A,v),sub(u,v))),Q=H(div(sub(B,v),sub(u,v)));for(let[k,z]of Q)P.set(k,(P.get(k)??0)-z);return P;}
function oneI(A,u,B){if(eq(A,B))return [];let p=sub(B,u),q=sub(A,u);return vp(div(eq(p,zero)?one:p,eq(q,zero)?one:q));}
function co(A,U,B){
 let J=new Map(),Q=[A,...U,B];
 function addT(W,L,s){for(let [k,a]of W)for(let [p,b]of L)J.set(k+'|'+p,(J.get(k+'|'+p)??0)+s*a*b);}
 for(let i=1;i<=3;i++){let z=U.filter((_,j)=>j!==i-1);addT(two(A,...z,B),oneI(Q[i-1],Q[i],Q[i+1]),1);}
 addT(two(Q[1],Q[2],Q[3],B),oneI(A,Q[1],B),-1);
 addT(two(A,Q[1],Q[2],Q[3]),oneI(A,Q[3],B),-1);
 return J;}


function part(nc){let R=new Map();for(let [x,a] of [[zero,1],[nc,-1]])for(let[y,b]of [[nb,1],[nc,-1]])for(let[o,c]of[[zero,1],[nb,-1]])for(let[k,z]of co(zero,[y,x,o],one))R.set(k,(R.get(k)??0)-a*b*c*z);return R;}
let A=part(f(-12)), B=part(one), J=new Map();
for(let[u,v,c]of [[one,nb,-1],[nb,nb,1],[one,zero,1],[nb,zero,-1]])for(let[a,d]of[[one,1],[nb,-1]])for(let[k,z]of co(one,[u,v,a],f(-12)))J.set(k,(J.get(k)??0)+z*c*d);
let keys=[...new Set([...A.keys(),...B.keys(),...J.keys()])];
let rows=keys.map(k=>[k,A.get(k)??0,B.get(k)??0,J.get(k)??0]).filter(([,a,b,c])=>a||b||c).map(([k,a,b,c])=>[k,a,b,c,a-b-c]);
text({rows,projection:rows.find(r=>r[0]==='3,13|5')});
```
H2:
```javascript


const ab=x=>x<0n?-x:x,g=(a,b)=>b?g(b,a%b):ab(a), f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=g(a,b);return[a/d,b/d]},add=([a,b],[c,d])=>f(a*d+c*b,b*d),sub=([a,b],[c,d])=>f(a*d-c*b,b*d),div=([a,b],[c,d])=>f(a*d,b*c);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], zero=f(0),one=f(1), nb=f(-9),nf=f(-18,19),nc=f(-189,19);
function vp([a,b]){let V=new Map();for(let [k,s] of [[a,1],[b,-1]]){
 let n=ab(k);if(!n)throw Error('zero factor');for(let p=2n;p*p<=n;p++)while(n%p===0n){V.set(Number(p),(V.get(Number(p))??0)+s);n/=p;}
 if(n>1n)V.set(Number(n),(V.get(Number(n))??0)+s);}
 return [...V].filter(([,e])=>e);}
function H(x){let B=new Map();if(!x[1]||eq(x,zero)||eq(x,one))return B;
 for(let [p,a] of vp(sub(one,x)))for(let [q,b]of vp(x))if(p!==q){let L=p<q?[p,q]:[q,p],k=L.join(',');B.set(k,(B.get(k)??0)+(p<q?-1:1)*a*b);}return B;}
function two(A,u,v,B){if(eq(A,B)||eq(u,v))return new Map();
 let P=H(div(sub(A,v),sub(u,v))),Q=H(div(sub(B,v),sub(u,v)));for(let[k,z]of Q)P.set(k,(P.get(k)??0)-z);return P;}
function oneI(A,u,B){if(eq(A,B))return [];let p=sub(B,u),q=sub(A,u);return vp(div(eq(p,zero)?one:p,eq(q,zero)?one:q));}
function co(A,U,B){
 let J=new Map(),Q=[A,...U,B];
 function addT(W,L,s){for(let [k,a]of W)for(let [p,b]of L)J.set(k+'|'+p,(J.get(k+'|'+p)??0)+s*a*b);}
 for(let i=1;i<=3;i++){let z=U.filter((_,j)=>j!==i-1);addT(two(A,...z,B),oneI(Q[i-1],Q[i],Q[i+1]),1);}
 addT(two(Q[1],Q[2],Q[3],B),oneI(A,Q[1],B),-1);
 addT(two(A,Q[1],Q[2],Q[3]),oneI(A,Q[3],B),-1);
 return J;}

const Phi={
 1:[['li',1,{a:-1},{b:1,a:-1}]],
 3:[['li',1,{g:2,a:-1},{b:1,f:1,a:-1}]],
 2:[['li',-1,{g:2,b:-1,f:-1},{a:1,b:-1,f:-1}],['li',-1,{b:-1},{a:1,b:-1}],['li',1,{g:1,f:-1},{f:-1}],['li',-1,{g:1,a:-1},{b:1,a:-1}],['prod',-1,{f:1,a:-1},{b:1,a:-1}]]
};
const words=(phi,d,roots)=>{
 let D=d==='g'?zero:f(1),S=d==='g'?f(9):f(10);
 function vfold(r){let q=new Map();for(let[k,v]of Object.entries(r)){let s=add(roots[k],D);let name=eq(s,zero)?null:div(S,s);if(name)q.set(name.join('/'),(q.get(name.join('/'))??0)+v);q.set('0/1',(q.get('0/1')??0)-v);}return [...q].filter(z=>z[1]);}
 let W=new Map();function a(k,v){W.set(k,(W.get(k)??0)+v);}
 for(let [kind,sign,R,B]of Phi[phi]) for(let [x,u]of vfold(R))for(let [y,v]of vfold(B)){
 let c=sign*u*v;
 if(kind==='li')a(x+';'+y,-c);else{a(x+';'+y,c);a(y+';'+x,c);}}
 return [...W].filter(z=>z[1]);
};

const parse=s=>f(...s.split('/').map(BigInt));
function part(eta){let roots={g:f(0),b:f(-1),f:sub(zero,eta),a:div(sub(zero,eta),add(one,eta))};
let W=words(2,'g',roots),R=new Map();for(let [z,s]of W){let[x,y]=z.split(';').map(parse);for(let[k,a]of co(zero,[y,x,zero],one))R.set(k,(R.get(k)??0)+s*a);}return R;}
let A=part(f(3)), B=part(f(-9,10)), J=new Map();
for(let[u,v,c]of [[one,zero,1],[nb,zero,1]])for(let[a,d]of[[one,1],[nb,-1]])for(let[k,z]of co(one,[u,v,a],f(-12)))J.set(k,(J.get(k)??0)+z*c*d);
let keys=[...new Set([...A.keys(),...B.keys(),...J.keys()])];
let rows=keys.map(k=>[k,A.get(k)??0,B.get(k)??0,J.get(k)??0]).filter(([,a,b,c])=>a||b||c).map(([k,a,b,c])=>[k,a,b,c,a-b-c]);
text({rows,projection:rows.find(r=>r[0]==='3,13|5')});
```

A clean replay of the three exact word tables and the residue interpolation reproduced the quoted projection.
