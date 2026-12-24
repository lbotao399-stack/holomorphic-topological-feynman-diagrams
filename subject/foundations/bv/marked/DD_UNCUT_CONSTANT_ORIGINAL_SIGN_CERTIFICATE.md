# Strict signs of BOTH original constant-marker named compensated DD amplitudes

**Statement.** In the physical parity-census setup, with old-terminal 1 profile identically one (constant marker R=0), the canonical actual source-normalized active and mixed coefficients satisfy
  E=5/126,
  −19481/10^6 < J < 19398/10^6.
Hence E−2J>0.00088 and E+2J>0.00072, strictly. These are individually named labels, with old cores (N,D,N,D,D,N) and (N,N,D,N,N,N), respectively, both with DD sourced ear and exterior N,N,D, in the fixed common orientation. The native old coefficients include the source factor 5/4; no exterior weight is included in E or J. There are no conductance/collision ratio windows and no numerical floating-point sign decision.

**Exterior scope.** With the old1 marker constant, the resolved old/exterior formula factorizes exactly: the named observable is (E±2J) times the effective exterior integral with its fixed common orientation. For the original exterior tents of the previous physical comparison, that integral has magnitude 5/48 (as also independently audited by the active projected tent value 25/6048=(5/48)(5/126)), so these two real physical tent observables have the same orientation as their active projected tent. Their magnitudes are respectively greater than (5/48)·0.00088 and (5/48)·0.00072. This says **nothing about all finite old1 Gaussian widths with those tents**: then the interior coefficient is O(|x0|/L) inside the exterior integral and no factorization into O(0) is legitimate. Since each finite signed ratio measure has finite variation, dominated convergence does imply the same signs for all sufficiently broad finite old1 Gaussians with these fixed exterior tents, with no explicit L threshold from this proof. Natural narrow/moderate Gaussian tent signs are not asserted. Exterior label reversal has its previously proved exact opposite orientation.

## Exact elementary sign majorant after all real and Gamma integration

Use the arctangent and Wick-opposition formulas in the [noise-elimination proof](DD_UNCUT_GAMMA_SIGN_ARCSINE_EXACT_ELIMINATION.md). Write l=1−t, r<1/(tl), α=1+t²r, P=1+(2−t)²r, b=1−t(2−t)r, Δ=αP−b²=4r, A=1−lα=t(1−tlr). At fixed scalar noise σ≥0 let d=Δ+Pσ, H=P²−b²>0, z0=2b√d/(d+H). The physical signed mark is
  M_σ=(2/π)[A atan z0 + l z0 L/(1+z0²)].
Here L<0 is the rank-one Wick log derivative. To bound it, set B=αΔ+b²σ. Directly
  −L=2α+B/d−(2B+4b²(P−α))/(d+H) ≤ 3α,
since P≥α and B≤αd. On the other hand |z0|≤|b|/√H, so |atan z0|≤arcsin(|b|/P)≤(π/2)|b|/P by convexity of arcsin and its chord. Also |z0|/(1+z0²)≤|sin(atan z0)|≤|b|/P. Therefore, using π>3 and averaging the positive noise law,
- if b≥0: M≤A b/P, and −M≤2lα b/P;
- if b<0: M≤2lα |b|/P, and −M≤A |b|/P.
This uses opposite signs of Wick and bare term, not a triangle bound on their full sum. All four upper integrands are nonnegative. The nonnegativity of A is strict on physical support.

## Native positive weight and common change of variables

The exact normalized native constant-marker density is J=∫ K_t(r) M(t,r) drdt, with
  K_t(r)=(5/(12π)) r/(1+t²r)^4 ∫_(tl)^(1/r) t Φ(t+t l²/w)(1−wr)^(3/2)/(w+l²)^(3/2) dw,
and Φ≤π/2. Keep the finite upper w support when using the bound:
  K_t(r)≤(5/12) t r/(√l(1+t²r)^4) (1−tlr)^(3/2) [1−√(rl/(1+l²r))].
Indeed (1−wr)≤1−tlr and the remaining integral of (w+l²)^(-3/2) has the displayed exact endpoint primitive. Put v=t r/(1+t²r), so 0<v<1 and b≥0 iff v≤1/2. Then
  A=t(1−v)/(1−tv), lα=l/(1−tv), |b|/P=t|1−2v|/(t+4lv),
  1−tlr=(1−v)/(1−tv), rl/(1+l²r)=lv/[t+(1−2t)v].
Consequently, integrating either covariance half with A|b|/P gives at most
  (5/12)∫∫ [t/√l] [v(1−v)|1−2v|/(t+4lv)]
     · [(1−v)/(1−tv)]^(3/2) [1−√(lv/(t+(1−2t)v))] dvdt;
using 2lα|b|/P instead gives at most
  (5/6)∫∫ √l [v|1−2v|/(t+4lv)]
     · [(1−v)/(1−tv)]^(3/2) [1−√(lv/(t+(1−2t)v))] dvdt.
These formulas follow by dr=(t(1−tv)^2)^(-1)dv and retain the actual native support 0<t,v<1.

## Positive upper: elementary left half plus 1024 exact monotone rectangles on right

For A b/P on v≤1/2, the denominator t+(1−2t)v≤1−v, so 1−√[lv/(t+(1−2t)v)]≤1−√(lv). Drop [(1−v)/(1−tv)]^(3/2)≤1. For v≤1/4 use t/(t+4lv)≤1−4lv (the denominator ≤1); for v≥1/4 use its upper t (the denominator ≥1). The elementary integration in l gives an upper
  (5/12)∫₀^(1/2) v(1−v)(1−2v)
    · {2−8v/3−√v(1−2v) if v≤1/4; 4/3−√v/2 if v≥1/4} dv
  =1907/101376−13√2/6048 <15772/10^6.
For the last estimate use √2>707/500 and exact rational multiplication. The integral equality is verified by the ordinary monomial powers on [0,1/4] and [1/4,1/2].

For 2lα|b|/P on v≥1/2 set z=√l and put R=(1−v)/(1−v+z² v), Q=z²v/[1−v+z²(2v−1)]. Its upper is the integral over z∈(0,1), v∈(1/2,1) of
  (5/3) [z²/(1+z²(4v−1))] v(2v−1) R^(3/2)(1−√Q).
The first factor z²/(...) increases z and decreases v; v(2v−1) increases v; R decreases both z,v; Q increases both. Thus use respectively (z_hi,v_lo), v_hi, and (z_lo,v_lo) for the last two factors on each box. Exact integer rounding on 32 subdivisions of each interval yields upper 222756515440/61440000000000 <3626/10^6. This proves J<19398/10^6.

## Negative upper: two more small monotone rational sums

For 2lα b/P on v≤1/2 the same z substitution gives
  (5/3) [z²v/(1+z²(4v−1))](1−2v) R^(3/2)(1−√Q).
The combined first bracket increases both z,v, so use both upper corners (this avoids the isolated formal 0/0 at z=1,v=0). The second takes v_lo and the last factors the lower-lower corner. The exact 32×32 result is 791754679745/61440000000000.

For A|b|/P on v≥1/2 the formula is
  (5/6) [(1−z²)/(1+z²(4v−1))] v(1−v)(2v−1) R^(3/2)(1−√Q).
The bracket decreases both, v(1−v) decreases v on this half, and 2v−1 increases. Use the corresponding lower-lower corner, v_lo and v_hi, and then lower-lower for the last factors. The exact 32×32 result is 810238301015/122880000000000. Their sum is <19481/10^6, proving −J<19481/10^6.

The portable exact replay below uses BigInt rational corners and integer square-root bounds scaled by 10^10: it rounds √R upward, √Q downward, and each positive product upward before summing the exact box areas. It verifies all final rational comparisons including both strict inequalities against 5/252. Displayed binary floating-point decimals are only commentary; neither the bounds nor their signs depend on them. This calculation uses just 3072 monotone rectangles for one-sided analytic majorants in two native coordinates; it is not a full Gaussian/quadrature sign integration. The remaining native t,r and noise corrections discarded here can only improve the respective one-sided comparator.

## Exact integer replay

```javascript
const S=10000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}
function runPositiveRight(n0){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  // z=i/n, y=(n+j)/(2n); use monotonicity of separate factors.
  let y=n+j, Y=y+1n, z=i, Z=z+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let b1num=Z*Z*n, b1den=n*n*n+Z*Z*(2n*y-n);
  let b2num=Y*(Y-n), b2den=2n*n*n;
  total+=ceil(b1num*b2num*A_num*AH*(S-QL),b1den*b2den*A_den*S);
 }
 // integrand scaling S; box area 1/(2n^2), global factor 5/3
 return {n:n0,sum:String(total), upper_num:String(5n*total),upper_den:String(6n*S*n*n),upper:Number(5n*total)/Number(6n*S*n*n)};
}
function runNegative(n0,which){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i, Z=z+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let b1num,b1den,b2num,b2den;
  if(which===0){
    // z² y/[1+z²(4y−1)] increasing z,y; 1−2y decreasing y.
    b1num=Z*Z*Y; b1den=2n*(n*n*n+Z*Z*(2n*Y-n));
    b2num=n-y; b2den=n;
  } else {
    // (1−z²)/[1+z²(4y−1)] decreasing z,y; y(1−y) decreasing and (2y−1) increasing for y≥1/2.
    b1num=(n*n-z*z)*n; b1den=n*n*n+z*z*(2n*y-n);
    b2num=y*(2n*n-y)*(Y-n); b2den=4n*n*n*n;
  }
  total+=ceil(b1num*b2num*A_num*AH*(S-QL),b1den*b2den*A_den*S);
 }
 let den=(which===0?6n:12n)*S*n*n, num=5n*total;
 return {n:n0,which,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

const q=runPositiveRight(32), n0=runNegative(32,0), n1=runNegative(32,1);
const N=x=>BigInt(x.upper_num), D=x=>BigInt(x.upper_den);
if(N(q)*1000000n>=3626n*D(q))throw Error("positive-right bound failure");
if((N(n0)*D(n1)+N(n1)*D(n0))*1000000n>=19481n*D(n0)*D(n1)) throw Error("negative loss bound failure");
if(707n*707n>=2n*500n*500n)throw Error("sqrt2 lower failure");
const directN=1907n*6048n*500n-13n*707n*101376n;
const directD=101376n*6048n*500n;
if(directN*1000000n>=15772n*directD)throw Error("direct bound failure");
if(19398n*252n>=5n*1000000n || 19481n*252n>=5n*1000000n)throw Error("threshold failure");
console.log({positive_right:q,negative_left:n0,negative_right:n1,positive_total_upper:"19398/1000000",negative_total_upper:"19481/1000000"});
```
