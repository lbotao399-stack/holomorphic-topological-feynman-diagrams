# Compact Abelian harmonic closure detects every odd trace

Use the flat compact complex torus × S¹ HT source model, ordinary finite U(1) charges q_j and the finite-rank harmonic gauge-orbit one-form ω(G)=Str(RΠS G). This note is about closedness of that harmonic splitting term alone. It is not an anomaly criterion, and no cancellation or invariance of a physical gauge functional is inferred.

## One shared local Fourier family

Take all real coordinates periodic with period 2π, z=x+iy, Q=dbar z∧∂bar+dt∧∂t and Q*=−4ι_(dbar z)∂z−ι_dt∂t. Then the nonzero-mode P symbol is contraction by v(k)=−i(2k_x,k_t)/|k|² on y-independent functions. Put p=(1,0), q_mode=(0,1), r=−p−q_mode in the x,t Fourier plane and use the compact generator T=i diag(q_j). Choose the real local profiles
V_(b,λ)=[b−4λ sin(r·(x,t))]dt T,   G=cos x T,   H=cos t T.
The constant part is flat but need not be globally gauge trivial. The nonconstant part has curvature λΩT at BOTH Fourier modes r and −r, with Ω=dbar z∧dt, since −4 sin r=2i(e^ir−e^−ir). For sufficiently small b no nonzero-mode denominator below vanishes.

At λ=0 the transferred harmonic maps are exactly the bare i,p: the constant connection preserves momentum and P vanishes on mode zero. Its dressed homotopy L_b on a nonzero mode in charge q_j is contraction by
v_b(k)=−i(2k_x,k_t)/[|k|²+b q_j k_t].
Indeed P(dt∧)P=(dt(v(k)))P; multiplication by b i q_j then yields the displayed rank-one geometric series. This exactly sums any number of constant background insertions, rather than enumerating large permutations.

## Two-generator response and all moments

The finite harmonic transport identity gives at first order in the nonconstant curvature
ξ_(G;H)=Str_H[p C L_b G L_b H i+p G L_b H L_b C i−p G L_b C L_b H i],
and dω=−ξ_(G;H)+ξ_(H;G) at this order. The only mode triples are (p,q_mode,r) and their simultaneous negatives, each cosine pair contributing the factor 1/4. There is no continuum truncation: starting and ending at the harmonic mode forces exactly these return paths, and every intermediate is evaluated by its actual reciprocal denominator.

For a fixed charge let h=b q_j, Δ0=Ω(v_0(p),v_0(q_mode))=−2, and let s=p+q_mode. At fixed h we must use v_h(−k)=−v_(−h)(k), NOT −v_h(k); the second and mixed placements do cross negative momenta. The exact six zero-mode return paths for the positive Fourier triple are as follows. Entries are in units Δ0·tr_channel(T³), with tr_channel(T³)=−i q_j³:
- The three terms of ξ_(G;H) are −1/[(1+h)(2+h)], −1/(2−h), −1/(1+h).
- The three terms of ξ_(H;G) are +1/(2+h), +1/[(1−h)(2−h)], +1/(1−h).

For clarity, in ξ_(G;H) the right-to-left insertion orders are (H,G,C), (C,H,G), (H,C,G), respectively. Their pairs of intermediate momentum arguments for the two propagators are (q_mode,s), (−s,−p), and (q_mode,−p); for ξ_(H;G) they are (p,s), (−s,−q_mode), and (p,−q_mode). These paths and the rank-two determinant signs give the entries above without identifying +/- denominators. In −ξ_(G;H)+ξ_(H;G), the terms carrying D_s+=2+h combine to 1/(1+h), and those carrying D_s−=2−h combine to 1/(1−h). The two remaining terms add a second copy of each. Thus the complex triple contributes Δ0·tr_channel(T³)·4/(1−h²); under full mode negation this is unchanged. The two cosine-pair factors 1/4 each then give the exact first-λ function
dω(G,H)=4i λ Σ_j q_j³/(1−b² q_j²)+O(λ²).
This expression is analytic near b=0; the coefficient of λ b^(2m) is precisely 4i Σ_j q_j^(2m+3). It detects every odd trace starting at the cubic. The two gauge tangents remain independent at small b,λ because their scalar Abelian differentials have distinct nonzero Fourier modes. The even-in-h result is obtained only *after* all six placements in a complex triple, not by treating the dressed symbol as odd in momentum.

## Exact q7-only first witness and classification

Take charge value (−1)^j j with multiplicity binomial(7,j), j=1,…,7. The omitted j=0 weight is neutral. The finite difference identity Σ_(j=0)^7 (−1)^j binomial(7,j) j^ℓ is zero for ℓ<7 and equals −7! at ℓ=7. Thus this explicit charge multiset has q1,q3,q5 traces zero and q7 trace −5040. In the single real-profile family above the coefficient λ b^4 of dω is exactly −20160 i. The same construction with any larger odd finite difference order isolates its first nonzero moment if desired. The companion replay below verifies these integers, the generic rational two-triple formula and sample exact b-arithmetic.

Consequently if ω is closed for ALL allowed local Fourier probes and every sufficiently small background, its odd moments q³,q⁵,… vanish successively. For finitely many distinct positive magnitudes a_l, let d_l be multiplicity(+a_l) minus multiplicity(−a_l). The equations are Σ_l d_l a_l³ (a_l²)^m=0. A finite Vandermonde system forces every d_l=0. Conversely sign-symmetric charges give a self-dual ordinary representation (zero weights harmless), and the invariant graded transpose makes the bare harmonic one-form ω vanish identically, hence closed, at all fixed analytic orders. Thus universal harmonic closedness is equivalent to charge-sign multiplicity symmetry in this stated compact Abelian source model.

The nonzero coefficients are curvature of a finite-rank splitting on the true gauge orbit, not the Ward curvature of the full source functional, which has its bulk term. No physical anomaly claim or conclusion about zero-mode integration is intended.

## Exact dressed-return and charge replay

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function rat(a,b=1n){let g=gcd(a,b);return b<0n?[-a/g,-b/g]:[a/g,b/g];}
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d), mul=([a,b],[c,d])=>rat(a*c,b*d), neg=([a,b])=>[-a,b];
const one=[1n,1n], two=[2n,1n], four=[4n,1n], zero=[0n,1n];
const inv=([a,b])=>rat(b,a), div=(a,b)=>mul(a,inv(b));
const modes={p:[1n,0n],q:[0n,1n],s:[1n,1n],r:[-1n,-1n],np:[-1n,0n],nq:[0n,-1n]};
const vp=([x,t],h)=>{const den=add([x*x+t*t,1n],mul([t,1n],h));return [div([2n*x,1n],den),div([t,1n],den)];};
const wedge=(a,b)=>neg(add(mul(a[0],b[1]),neg(mul(a[1],b[0])))); // includes (-i)^2
function sixPaths(h,sign=1n){
 const v=Object.fromEntries(Object.entries(modes).map(([k,[x,t]])=>[k,vp([sign*x,sign*t],h)]));
 return {gh:[wedge(v.q,v.s),wedge(v.r,v.np),wedge(v.np,v.q)],
         hg:[wedge(v.p,v.s),wedge(v.r,v.nq),wedge(v.nq,v.p)]};
}
const chargeTerm=(q,b)=>{
 const h=mul([q,1n],b),color=[-(q**3n),1n]; // in units i
 function triple(sign){const {gh,hg}=sixPaths(h,sign);
   return mul(add(hg.reduce(add),neg(gh.reduce(add))),color);}
 const sum=mul([1n,4n],add(triple(1n),triple(-1n)));
 const closed=div([4n*q**3n,1n],add(one,neg(mul(h,h))));
 if(sum.join("/")!==closed.join("/"))throw Error("dressed Fourier mismatch");
 return sum;
};
const binom=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};
const q=Array.from({length:7},(_,j)=>{const k=j+1;return [BigInt(k*(k%2?-1:1)),binom(7,k)]});
const moment=n=>q.reduce((s,[v,m])=>s+m*v**BigInt(n),0n);
if([1,3,5].some(n=>moment(n))||moment(7)!==-5040n)throw Error("finite difference mismatch");
const at_b=q.reduce((s,[v,m])=>add(s,mul([m,1n],chargeTerm(v,[1n,16n]))),zero);
if(at_b[0]===0n)throw Error("nonzero rational test expected");

console.log(JSON.stringify({moments:[1,3,5,7].map(n=>String(moment(n))),q7_coefficient:String(4n*moment(7)),sample_at_b_1_over_16_in_units_i:at_b.join("/"), paths_at_h_1_over_4:Object.fromEntries(Object.entries(sixPaths([1n,4n])).map(([k,v])=>[k,v.map(a=>a.join("/"))]))}));
```
