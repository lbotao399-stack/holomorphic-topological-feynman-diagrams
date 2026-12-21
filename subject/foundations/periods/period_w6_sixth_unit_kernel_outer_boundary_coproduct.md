# Sixth endpoint unit-kernel coproduct and a low-degree actual residue target

> **Direct cross-check reconciled (2026-12-21).** The temporary discrepancy came from a missing multiplicity in the independent sixth-specialization adapter. Restoring it exactly reproduces the original complete sixth projection. See [the reconciled moving-letter replay and the independent seventh projection](period_w6_sixth_replacement_and_seventh_fixed_word_projection.md). The rational forest residues were unaffected.

Scope: the single actual G3g channel of the fixed fifth W6 endpoint, transported to the sixth edge v=t04 at the pinned remaining outside slice (all remaining resistances one except t06=2). This note (i) bounds the rational actual coefficient as a function of the sixth resistance, and (ii) computes a concrete **complete boundary projection of the unit sixth kernel**, including the interior-locus monodromy cut. It does not compute the needed actual sixth residue or eliminate other numerator channels, so no global sixth weight-four claim.

## Actual sixth coefficient reduces to one scalar residue in this channel

Let ρ(v)=Res_(u:g=0) Res_(t:L=0) G3(t,u;v), as in the previously checked fifth residue. Write d=20+12v, h=2v, j=13+6v, g₀=18v. The two exact cut values ρ(1)=8548 and ρ(2)=36870 modulo 65521 show nonconstancy, not a nonzero residue. In local uniformizers T=L,G=g,
t=(T−G−h)/d, u=(G−g₀)/d, J=(hG+jT)/d.
As in the signed nested residue formula, G3 uses w₀=Gt, and no affine divisors in v outside d and h enter the coefficient extraction: all forest coefficients are polynomial in physical resistances, and powers of the local evaluation substitutions and dT/dt=d,dG/du=d only introduce d and h. Thus the only possible finite v poles are 0 and d=0.

The pole orders can be bounded without interpolation by exact local scaling of the full **signed** numerator, denoting W=Lz+Gt, V=Ly+W+J as before:
* v→0: set T=vτ,G=vγ,W=v²ω,V=v²χ,x=vX. Then t,u,z=O(v), y=O(1), and U_W6=v³ times a regular scaled Kirchhoff polynomial because T U=−W²+(W+h t)V+xTV. The set of small edges (x,z,t,u,v) contains two independent cycles; any cotree term uses at least two of them, hence each of the six forest factors contributes v² and F² contributes v²⁴ or more. The differential scale for x,y,z,t,u is v⁵ (dy/dχ and dz/dω each v/τ, dt du scale v²/d²); r=v contributes once. Thus the coefficient is O(v^(24+6−42))=O(v^-12).
* d→0: set W=W'/d,V=V'/d,x=X/d, and keep T,G. All five integrated resistances scale as d^-1; U_W6=d^-2 times a regular scaled polynomial. The set of five edges (x,y,z,t,u) must retain at least two edges in any spanning tree: retaining only their common arm z cannot connect vertices2,3 to the rest, and retaining only a different edge isolates one of them. Thus any factor term uses at most three of these five. The (12,02) wedge excludes x,y and can use at most two of the remaining z,t,u by star3. Hence deg F≤17 in the five, F²=O(d^-34). Including d^-5 measure and U^-14 supplies O(d^-11) (r finite).
* v→∞: set T=vτ,G=vγ,W=vw,V=vχ, and leave x. Then all five physical integration variables remain at finite homogeneous scale (t,u ratios use d∼v), U_W6=v times its scaled polynomial, and the plus current numerator Y04 excludes v, so F=O(v^5). Including r=v gives O(v^-3).

These are bounds on the nested coefficient, not absolute integration estimates on a moving singular complex domain. In each scaling the normalized B-pole expansion used for G3 and the evaluations W₀=Gt are rational power series in the small outside parameter with no additional vanishing scalar units: the factors d and h are precisely extracted by the displayed scales; the other surviving divisors are formal local coordinates τ,γ,V,W. Taking the same local residue coefficient commutes with extracting this finite outside valuation. Consequently
**ρ(v)=P(v)/[v^12(20+12v)^11], deg P≤20.**
A fixed-prime reconstruction would need only 21 regular cuts, not an unbounded interpolation search; the bounded exact sweeps at 1 and 2 are the first two actual checks, not sufficient for extraction of its residues. Let R=Res_(v=0)ρ. Decay O(v^-3) makes Res_(d=0)ρ=−R. At top weight, rational exact parts can be integrated by parts and lower weight. Thus this actual channel's sixth top component is proportional to only **one scalar** R, times
−H,   H=∫_(η=∞)^3 K₃g(η) dlog(η+9/10),
since dv/v−dd/d=−dlog(η+9/10). R is not computed here. The other actual channels are not absorbed into this unit-kernel reduction.

## Fixed-boundary coproduct of the unit H, including the internal cut

Use κ=9 and
K₃g(η)=FP∫_(ξ=κ)^∞ Li₂(−ξ²/[(1+η)ξ+η]) dξ/ξ
as the signed fixed fifth kernel, with its known log-product conventions. Write ℓ=−9/10. In the sixth η alphabet {0,−1,1,±1/2,−9,ℓ,3,∞}, prime **13** occurs in the distance between different finite letters **only** in the pair (3,ℓ), from 3−ℓ=39/10. Thus the prime-13 projection of the log slot of δ_(3,1)H has three contributions:
1. Δ_(3,1), omit the final kernel letter ℓ, contributes K₃g(3).
2. Flipped Δ_(1,3), retain final ℓ, subtracts the fixed boundary value K₃g(ℓ).
3. Flipped Δ_(1,3), retain a first internal ℓ from the moving-puncture K₃g word, subtracts the weight-three integral J_int of its first-entry monodromy quotient from ℓ to 3 against dlog(η−ℓ). Retaining a strictly middle letter leaves a product of two omitted nonempty words; it is killed by the indecomposable weight-three projection. Constant log products and basepoint corrections likewise vanish in that projection.

The third contribution cannot just be omitted by comparing K at two ordinary outside points. It is nevertheless explicit. The only moving singularity that meets the lower ξ endpoint at η=ℓ is ξ_* = −η/(1+η), from D=(1+η)ξ+η=0 in the Li₂ argument. When η crosses to the left of ℓ, the quotient of the discontinuity by 2πi is
M(η)=∫_κ^ξ_* log(−ξ²/D) dξ/ξ.
Indeed on this interval the Li₂ argument crosses its standard cut from the two sides; its derivative in η has positive sign there, fixing χ orientation. On the complementary interval branch contributions cancel locally. Substituting s=κ/ξ_* into this elementary definite integral yields
**M=ζ₂−Li₂(s)+log²s−log[κ(κ+s)] log s**,
s=−κ(1+η)/η. It vanishes at s=1, so the lower cut is defined by a continuous common limit. Also dlog(η−ℓ)=dlog(s−1)−dlog(s+9) with κ=9, and the upper η=3 gives s=−12. Thus
J_int = Reg∫_(s=1)^(-12) M(s) [dlog(s−1)−dlog(s+9)]
as a weight-three word expression on a continued path. Signs of rational cut logs/tangents are torsion in the projected symbol, and path changes give lower/product corrections to this projected boundary calculation. In chronological hyperlog notation, the nonconstant weight-two input M modulo constant products is the four inner words (1,0), (0,0), (−9,0), (0,−9) with coefficients (1,2,−1,−1), based at s=1. Appending outer letter 1 or −9 with opposite signs evaluates J_int at −12. This includes the internal cut rather than using only boundary arithmetic.

For a comparison wholly at rational boundary pairs: compactify the K endpoints by s'=9/ξ. At η=3 the three rational moving letters in K₃g are −9,−3,−12. At η=ℓ they become −9,10,1; the moving letter reaches the endpoint but the complete logs/dilogs have finite common limit (local log-squared is integrable). Apply the exact weight-three δ_(2,1) cut formula to these two endpoint functions and J_int. In the indecomposable weight-three prime projection (2∧13)⊗2, the three columns are **−20, 0, −12**, so K₃g(3)−K₃g(ℓ)−J_int has **−8**. This is a nonzero **unit-kernel** boundary projection, with all contributing pairs retained. Its actual-channel coefficient is proportional to R, not determined here; different signed channels could also interfere in a full sixth projection. Therefore it is not evidence that the signed sixth endpoint has nonzero weight four.

Exact unit-kernel boundary comparison (standalone JS set text=console.log). This checks all columns by exact rational letters and prime-factor coproducts, not a numerical comparison:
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

function part(nb,nf,nc){let R=new Map();for(let x of [zero,nc])for(let [y,e]of [[nb,1],[nf,1],[zero,-1],[nc,-1]])for(let [k,z]of co(zero,[y,x,zero],one))R.set(k,(R.get(k)??0)+e*z);return R;}

let A=part(f(-9),f(-3),f(-12)),B=part(f(-9),f(10),one),J=new Map();
for(let [u,v,c]of [[one,zero,1],[zero,zero,2],[nb,zero,-1],[zero,nb,-1]])for(let [a,d]of [[one,1],[nb,-1]])
 for(let [k,z]of co(one,[u,v,a],f(-12)))J.set(k,(J.get(k)??0)+z*c*d);
let keys=[...new Set([...A.keys(),...B.keys(),...J.keys()])];
let rows=keys.map(k=>[k,A.get(k)??0,B.get(k)??0,J.get(k)??0]).filter(([,a,b,c])=>a||b||c).map(([k,a,b,c])=>[k,a,b,c,a-b-c]);
text({rows,projection:rows.find(r=>r[0]==='2,13|2')});

```
