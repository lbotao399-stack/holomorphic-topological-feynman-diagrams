# Explicit broad-Gaussian width threshold for both original DD exterior tents

Use the same two actual named compensated DD labels, old core (N,D,N,D,D,N) or (N,N,D,N,N,N), DD sourced ear, exterior N,N,D and the original exterior tents f0=tent_(A/2), g=tent_A at root A. Replace the constant old-terminal 1 profile by the even Gaussian exp[−(x1/L)^2]. With the same calibrated exterior orientation as the constant-marker theorem, **both complete physical uncut responses are strictly positive for every L≥75 A**. This is a conservative sufficient threshold, not a transition prediction or a sign at narrow/moderate width.

The starting exact gaps from the [constant-marker sign certificate](DD_UNCUT_CONSTANT_ORIGINAL_SIGN_CERTIFICATE.md) are O_−(0)=E−2J>0.00088 and O_+(0)=E+2J>0.00072, with native E=5/126 and the mixed/active source factor 5/4 already included. Below μ_± are the actual signed folded native measures in w=|x1/x0|, so O_±(R)=∫exp(−R² w²)dμ_±(w).

## Quantitative first moment, using sign cancellation before taking absolute values

We prove ∫ w d|μ_±|(w)<45/8. The known full total variation bound is 5/6: active bare mass 5/36 and absolute ear bound 2; mixed absolute Wick envelope including source ≤5/36 and absolute ear bound 2; take active plus twice mixed. Thus w≤4 contributes at most 10/3. On w>4 set v=1/w=|y/x|∈(0,1/4), and bound the signed **folded** density of each chart before taking absolute values. This order matters: using an unfurled absolute real measure near y=0 would fail to give a first ratio moment.

Let W(x,y)=sgn(y)[fλ(y+x)−fλ(y−x)]. It is odd in y and |W|≤2. At ratio y=±v x, the Wick factor is unchanged, so the two signed images have common Jacobian |x| and their difference uses p(x,vx)−p(x,−vx) for the real Gaussian density. The elementary bound |e^(−a)−e^(−b)|≤|a−b|e^(−min(a,b)) suffices.

**Active bound.** At fixed h the p(x,y) density is [2√h/π]exp[−h(x+y)²−(y−x)²]. The x² precisions in the two folded branches are h(1±v)²+(1∓v)², differing in magnitude by 4v|h−1| and each at least (1−v)²(1+h). The integral ∫|x|³ e^(−k x²)dx=1/k² gives an upper on the folded density magnitude divided by v of
  (16/π)(1−v)^(-4) √h/(1+h).
With active bare normalized mass 5/36 and h density 3(1+h)^(-4) this integrates to (25/96)(1−v)^(-4), using B(3/2,7/2)=5π/128. Gamma auxiliary variation costs nothing additional since |W|≤2 uniformly.

**Mixed bound.** In canonical units t∈(0,1), l=1−t, r>0, the true endpoint density is [1/(4π√r)]exp[−([(2−t)x+ty]²+(y−x)²/r)/8], and the Wick multiplier is 1−l x². At y=±v x the precisions k±=[(2−t)±tv]²+(1∓v)²/r differ by 4v|t(2−t)−1/r|≤4v(1+1/r), and their minimum k is at least (1−v)²[(2−t)²+1/r]. Integrate |x|³(1+l x²)e^(−k x²/8), which equals (8/k)²+2l(8/k)³. The conditional folded density magnitude divided by v is at most
  [16/π] (1+1/r)/(√r k²) · [1+16l/k].
Here (1+1/r)/(√r[(2−t)²+1/r]²)≤√r/(1+r)≤1/2 and l/(2−t)²=l/(1+l)²≤1/4. Thus the bound is (8/π)(1−v)^(-4)[1+4/(1−v)²]. The positive native time mass K_t(r)drdt is at most 5/36 over all t,r: the known source-normalized absolute Wick envelope is bounded by 5/36, and the bare positive integrand is dominated by that envelope before normalization. Therefore the fully mixed folded density divided by v is bounded by (5/36) times this last expression.

Use ∫₀^(1/4)(1−v)^(-4)dv=37/81 and ∫₀^(1/4)(1−v)^(-6)dv=781/1215. The first ratio moment for either named sign is consequently at most
  10/3 + (25/96)(37/81) + [20/(9π)] [(37/81)+4(781/1215)] <45/8
by π>25/8. This is uniformly based on the **signed folded** chart densities; it does not assert integrability of the unfurled absolute moment. The Fourier plus or minus of the two mixed copies costs their common magnitude twice.

## Finite-width propagation through the exact physical exterior tents

Since 0≤1−exp(−s²)≤s for every s≥0, the first ratio moment gives the exact global modulus
  |O_±(R)−O_±(0)| ≤ (45/8) R.
The effective exterior weight in the fixed physical orientation is W(x)=f0(x)g(x)/(4A) because g(A)=0. Direct tent integrals give ∫W=5/48 and ∫|x| W=A/64, so their ratio is 3A/20. The full finite-width observable is ∫ W(x) O_±(|x|/L) dx, not O_±(0) times its exterior mass. Comparing correctly inside the integral, the deviation divided by the positive exterior mass is at most
  (45/8)(3A/20)/L ≤ 9/12800 = 0.000703125 when L≥1200A.
This is below each exact constant-marker gap above. In particular its normalized positive residual exceeds 0.000176875 for the minus label and 0.000016875 for the plus label, before multiplying the same 5/48 exterior mass. The external NND sign convention is the prior one; DD,N flips the entire physical result exactly. No sampled width, local ratio positivity or assumption of monotonicity in L is used. The accompanying exact rational checker verifies these bounds without floating-point sign decisions.

## Sharper audited threshold: L≥75 A

The same folded-density estimate improves the sufficient width by retaining its linear tail rather than collapsing to a first moment. For v=|y/x|≤1/4, the named folded v-density (either sign) has absolute value ≤20 v: the previous upper at v=1/4 is
  (25/96)(4/3)^4 + [20/(9π)](4/3)^4[1+4(4/3)^2] <20
by π>25/8. For 0<R≤1/4 split the Gaussian error on this tail at v=R, using 1−exp(−R²/v²)≤min(1,R²/v²). The remainder w≤4 has error at most 16R² times TV≤5/6. Hence
  |O_±(R)−O_±(0)| ≤ R²[70/3+20 log(1/(4R))].
The inequality extends continuously at R=0. This does not use, nor require the sign of, the exact asymptotic far-ratio coefficient.

Let B=L/A. Under the original exterior tents normalized to unit mass, elementary polynomial and logarithmic integrals give
  E[(x/A)^2]=7/200,
  E[(x/A)^2 log(A/(2|x|))]=269/12000.
For the second use ∫₀^(1/2) s^j log(1/(2s)) ds=(1/2)^(j+1)/(j+1)^2 with j=2,3,4 weighted by 1,−3,2; the tent normalization multiplier is 24/5. For B≥75 the above tail bound is valid throughout |x|≤A/2. Substituting R=|x|/L and integrating gives the exact normalized upper loss
  [253/200+(7/10)log(B/2)]/B².
This is decreasing for B≥75 by differentiation. Since exp(11/3)>75/2 by its positive Taylor terms through degree 7, at B=75 the loss is strictly less than 2299/3375000<0.000682, still below both certified constant-marker gaps. Thus **both actual original exterior tents with old1 Gaussian exp[−(x1/L)² are unconditionally signed in the active orientation for every finite L≥75A**. This supersedes the weaker 1200A sufficient threshold (retained above as an independent elementary moment argument). The exterior-reversed labels have the opposite sign, and the conclusion still does not give necessity or any narrower-width crossover.

## Exact rational replay

```javascript
const f=(a,b=1n)=>[a,b], mul=(x,y)=>[x[0]*y[0],x[1]*y[1]], add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]], sub=(x,y)=>add(x,[-y[0],y[1]]), lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
function ck(x,y,label){if(lt(x,y)||lt(y,x))throw Error(label);}
const atom=f(25n,96n), folded=f(160n,225n); // 20/(9*pi) with pi>25/8
let tailB=mul(f(256n,81n),add(atom,mul(folded,add(f(1n),f(64n,9n)))));
if(!lt(tailB,f(20n)))throw Error("ratio tail bound");
let first=add(f(10n,3n),add(mul(atom,f(37n,81n)),mul(folded,add(f(37n,81n),f(3124n,1215n)))));
if(!lt(first,f(45n,8n)))throw Error("first-moment bound");
const poly=[1n,-3n,2n];
function tentMoment(k,log){let s=f(0n); for(let j=0;j<3;j++){let p=BigInt(k+j+1);s=add(s,f(poly[j],2n**p*(log?p*p:p)));}return mul(f(1n,2n),s)}
ck(tentMoment(0,false),f(5n,48n),"tent mass");
ck(tentMoment(1,false),f(1n,64n),"tent first moment");
ck(mul(f(48n,5n),tentMoment(2,false)),f(7n,200n),"tent second moment");
ck(mul(f(48n,5n),tentMoment(2,true)),f(269n,12000n),"tent logarithmic moment");
let c0=add(mul(f(70n,3n),f(7n,200n)),mul(f(20n),f(269n,12000n)));ck(c0,f(253n,200n),"constant in loss");
let e=f(1n),term=f(1n);
for(let j=1n;j<=7n;j++){term=mul(term,f(11n,3n*j));e=add(e,term);}
if(!lt(f(75n,2n),e))throw Error("log bound");
let loss=mul(f(1n,5625n),add(c0,mul(f(7n,10n),f(11n,3n))));
ck(loss,f(2299n,3375000n),"finite-width loss");
if(!lt(loss,f(72n,100000n))||!lt(loss,f(88n,100000n)))throw Error("sign margins");
console.log("Exact broad-width DD tent bounds passed.");
```
