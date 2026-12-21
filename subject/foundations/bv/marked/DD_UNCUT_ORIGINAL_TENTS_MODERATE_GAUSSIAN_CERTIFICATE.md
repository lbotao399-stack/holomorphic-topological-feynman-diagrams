# Full uncut sign at L≥10A for both original DD tent labels

With the same original physical exterior tents f0=tent_(A/2), g=tent_A and the same pure zero-centered old1 Gaussian exp[−(x1/L)^2], **both actual named compensated DD labels E−2J and E+2J have the active orientation for every finite L≥10A**. Their respective original K4 labels are (N,D,N,D,D,N) and (N,N,D,N,N,N), both DD ears, N,N,D exterior. Exterior reversal negates the actual response. This supersedes the earlier L≥75A sufficient bound. It gives no necessity, no claim at narrower widths, and uses no interpolation or conductance cutoff.

## Preserve covariance signs before taking width-loss bounds

Let x=x1,y=x0 in canonical orientation, W=sgn(y)[fλ(y+x)−fλ(y−x)], and separate the mixed mark into its bare and Wick pieces, B=E W and T=l E x²W, so J is the native integral of B−T. In physical mixed native coordinates t,r, b=Cov(x,y)=1−t(2−t)r. For any fixed positive absolute ratio, pairing y↔−y in the signed ratio density makes both bare and Wick measures have the sign of b, because W has sign xy and the centered bivariate normal's sign imbalance has the sign of b. This is pointwise in r,t, even with the independent Gamma average. The width applies the nonnegative damping exp[−R² (x/y)²] to those signed ratio measures, R=|x0|/L.

Therefore the **upward** width loss to J, J(R)−J(0), is bounded using only the damped-away Wick magnitude on b≥0 and bare magnitude on b<0. Conversely the **downward** loss J(0)−J(R) uses only bare on b≥0 and Wick on b<0. No arbitrary absolute variation of the full mixed O(R) is used.

## Active width loss is a small positive ratio tail

The h↔1/h paired active DD ratio measure is positive for every absolute ratio and has total E(0)=5/126. Put v=|y/x|. At each native h, the two Gaussian x precisions k±=h(1±v)²+(1∓v)² have difference 4v(h−1) and product ≥(1+h)²(1−v²)². With |W|≤2, integrate |x| against their signed exponential difference exactly, giving factor |k_+−k_-|/(k_+k_-). Pair h<1 with its reciprocal; the time weight gains 1−h², reducing the positive folded v density bound to
  dE/dv ≤ (5/48) v/(1−v²)².
Indeed the needed integral is ∫₀¹ √h(1−h)²/(1+h)^5 dh=π/64 by inversion and elementary Beta integrals, and the prefactor is (5/12)(16/π). In particular on v≤1/2 the bound is (5/27)v, and on v>1/2 the total positive mass is ≤5/126.

## Mixed tail coefficients and positive-native rational bounds

At y=±v x the mixed precisions are k±=m+n v²±2v[t(2−t)−1/r], with m=(2−t)²+1/r and n=t²+1/r≤m. Their product is ≥(m−n v²)²≥m²(1−v²)². Using ∫|x|e^(−k x²/8)dx=8/k and ∫|x|³e^(−k x²/8)dx=64/k², the fixed-shape folded bare and Wick density magnitudes satisfy
  bare: C0(t,r) v/(1−v²)^2,
  Wick: C2(t,r) v(1+v²)/(1−v²)^4,
  C0=16|b|/(π r^(3/2)m²), C2=(16l/m)C0.
These follow from exact differences of 1/k and 1/k², respectively, after invoking |W|≤2. All bounds are for the signed-folded densities, not for an unfurled absolute ratio divergence.

The following strictly upper rational bounds, in units 10^(−6), are sufficient; each includes integration against the actual positive source-native K_t(r) on the specified b sector.
                      b≥0   b<0
  total bare mass     25205 35378
  total Wick mass     12887  3626
  tail coefficient C0 40409 16394
  tail coefficient C2 35748 10679

For reproducibility these are exact positive upper sums, not approximations to a signed integral. Use from the [constant-marker certificate](DD_UNCUT_CONSTANT_ORIGINAL_SIGN_CERTIFICATE.md)
  K_t(r)≤(5/12) t r/(√l(1+t²r)^4) (1−tlr)^1.5 (1−√[rl/(1+l²r)]).
Set Y=t r/(1+t²r), z=√l, R0=(1−Y)/(1−Y+z²Y), Q=z²Y/[1−Y+z²(2Y−1)], D=1+z²(4Y−1). The b≥0 sector is Y≤1/2, b<0 is Y≥1/2. The exact bare conditional total magnitude is bounded by |b|/P, where P=Var(y), from the single-arctangent formula and convex arcsin chord. The Wick magnitude is bounded by 2lα|b|/P from its opposing derivative, α=Var(x). Thus their physical native integral upper integrands in (z,Y) are respectively
  (5/6) Y|1−2Y| D^(−1) R0^1.5(1−√Q),
  (5/3) z²Y|1−2Y| D^(−1) R0^1.5(1−√Q).
(The bare formula has additionally dropped 1−tY≤1.) The corresponding C0 upper integrand is
  (40/(3π)) √(1−z²)[Y(1−Y)]^1.5 |1−2Y| D^(−2)(1−√Q),
and C2 multiplies it by 16z²Y/D. These follow by substitution into C0,C2, with m=(t+4lY)/Y; the factors (1−tY)^1.5 cancel exactly against the same factors in the native K upper.

Use 32×32 rational boxes on each half Y domain. R0 decreases both coordinates, Q increases both, and z²Y/D increases both. For the bare Y/D factor use Y upper and the z endpoint minimizing D at that Y. For tail bounds on z≤1/2, square factors and use separate monotone corner extrema in the displayed formula. For z≥1/2 avoid the possible denominator corner loss by writing
  √(1−z²) Y^1.5 / D² = √p0(1−p0)^1.5/(8z³),  p0=(1−z²)/D,
which decreases p0 in both coordinates; bound √p0 and (1−p0)^1.5 at their separate corners, and note the Wick multiplier is exactly 4(1−p0). Use 40/(3π)<64/15. The portable replay below implements these exact BigInt corner bounds and outward square roots, returns the table above, and verifies all rational final margins. These are 2D smooth positive envelope sums, not a large multidimensional signed quadrature or a use of Gaussian numerical samples.

## Exact tent integration and L≥10A

Split each ratio measure at v=1/2. On v>1/2 the damping loss is at most 4R² times its total mass. On v≤1/2 its density bound is Cv, with C=5/27 active, C=(16/9)∫C0 bare on the selected sector, and C=(320/81)∫C2 Wick. Splitting again at v=R gives loss ≤C R²[1/2+log(1/(2R))] for R≤1/2.

Combine active plus twice the appropriate adverse mixed sectors to obtain constants (A_±, B_±) with named loss ≤R²[A_±+ B_±(1/2+log(1/(2R)))]. Precisely A_−=4(5/126)+8(0.012887+0.035378), B_−=5/27+2[(16/9)0.016394+(320/81)0.035748]; and A_+=4(5/126)+8(0.025205+0.003626), B_+=5/27+2[(16/9)0.040409+(320/81)0.010679]. All decimals here are terminating exact rational upper bounds.

For the original exterior tents with normalized positive weight, E_tent[(x0/A)²]=7/200 and E_tent[(x0/A)² log(A/(2|x0|))]=269/12000, by the already published exact tent elementary integrals. At d=L/A the normalized loss bound is
  [A_±(7/200)+B_±(7/400+269/12000+(7/200)log d)]/d².
It decreases for d≥10 (differentiate; the positive 1/2 term already cancels the log derivative contribution). Upping log10 to 7/3 is exact by the positive exponential series through degree six. Therefore for every d≥10, the normalized loss is <0.00084 for minus and <0.00065 for plus, below the certified constant-marker normalized positive gaps 0.00088 and 0.00072, respectively. Multiplying by the physical exterior mass 5/48 retains strict signs. No claim below the certified range is implied by this calculation.

## Directed exact replay

```javascript
const S=10000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}

function runBare(n0,which){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i, Z=z+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let zz=2n*Y<n?Z:z;
  let b1num=Y*n*n, b1den=2n*(n*n*n+zz*zz*(2n*Y-n));
  let b2num=which===0?n-y:Y-n,b2den=n;
  total+=ceil(b1num*b2num*A_num*AH*(S-QL),b1den*b2den*A_den*S);
 }
 let den=12n*S*n*n, num=5n*total;
 return {n:n0,which,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}
function runWickNeg(n0){const n=BigInt(n0);let total=0n;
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
function runWickPos(n0,which){const n=BigInt(n0);let total=0n;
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
const upRoot=(a,b)=>{let q=ceil(a*S*S,b), z=isqrt(q);return z*z===q?z:z+1n};
const downRoot=(a,b)=>isqrt((a*S*S)/b);
function runMass(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=downRoot(Q_num,Q_den);
  let num=(S-QL)*(which===0?n-y:Y-n), den=S*n;
  let pU_num=(n*n-z*z)*n,pU_den=pU_num+2n*z*z*y;
  let pL_num=(n*n-Z*Z)*n,pL_den=pL_num+2n*Z*Z*Y;
  if(2n*Z<=n){
    let g=which===0?Y:y;
    let wnum=g*(2n*n-g),wden=4n*n*n;
    let dh=(2n*y<n?Z:z);
    let dnum=n*n*n+dh*dh*(2n*y-n), dden=n*n*n;
    num*=upRoot(n*n-z*z,n*n)*wnum*upRoot(wnum,wden)*dden*dden;
    den*=S*wden*S*dnum*dnum;
  }else{
    let pp=pL_den-pL_num, gy=2n*n-y;
    num*=upRoot(pU_num,pU_den)*pp*upRoot(pp,pL_den)*n**3n*gy*upRoot(gy,2n*n);
    den*=S*pL_den*S*8n*z**3n*2n*n*S;
  }
  if(wick){num*=4n*(pL_den-pL_num);den*=pL_den;}
  total+=ceil(num*S,den);
 }
 let den=30n*S*n*n,num=64n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

const rat=(a,b=1n)=>[a,b], mul=(a,b)=>[a[0]*b[0],a[1]*b[1]], add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]], lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function confirm(o,x){if(!lt([BigInt(o.upper_num),BigInt(o.upper_den)],rat(x,1000000n)))throw Error("native integer certificate failed");return o;}
const massBP=confirm(runBare(32,0),25205n),massBN=confirm(runBare(32,1),35378n);
const massWP=confirm(runWickPos(32,0),12887n),massWN=confirm(runWickNeg(32),3626n);
const tailBP=confirm(runMass(32,0,0),40409n),tailBN=confirm(runMass(32,1,0),16394n);
const tailWP=confirm(runMass(32,0,1),35748n),tailWN=confirm(runMass(32,1,1),10679n);
let e=rat(1n),term=rat(1n);
for(let j=1n;j<=6n;j++){term=mul(term,rat(7n,3n*j));e=add(e,term);}
if(!lt(rat(10n),e))throw Error("log10 upper failed");
function loss(m,b,w){
 let A=add(rat(20n,126n),rat(8n*m,1000000n));
 let B=add(rat(5n,27n),add(rat(32n*b,9n*1000000n),rat(640n*w,81n*1000000n)));
 return mul(rat(1n,100n),add(mul(A,rat(7n,200n)),mul(B,add(rat(7n,400n),add(rat(269n,12000n),rat(49n,600n))))));
}
if(!lt(loss(48265n,16394n,35748n),rat(84n,100000n)))throw Error("minus width loss");
if(!lt(loss(28831n,40409n,10679n),rat(65n,100000n)))throw Error("plus width loss");
console.log({massBP,massBN,massWP,massWN,tailBP,tailBN,tailWP,tailWN});
```
