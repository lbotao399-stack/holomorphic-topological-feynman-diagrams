# Both original named DD exterior tents are signed for L≥(5/2)A

This improves the earlier L≥10A sufficient threshold for the SAME actual named compensated DD labels with the SAME original exterior tents f0=tent_(A/2), g=tent_A and zero-centered Gaussian exp[−(x1/L)^2] at old terminal 1. The two old cores are (N,D,N,D,D,N) and (N,N,D,N,N,N), with DD ears and N,N,D exterior. Their full cutoffs-removed responses both have their active orientation for every finite L≥(5/2)A. The exterior-reversed counterparts are exactly opposite. No necessity, narrow-width sign, or crossover at smaller L is asserted.

The improvement comes from new angle-dependent bounds on the **constant-marker** mixed J, not a finer Gaussian grid. The previous exact one-sided finite-width loss constants can therefore be reused verbatim.

## Improve the bare and Wick caps before native integration

Use the common notation α=Var x, P=Var y, b=Cov(x,y), l=1−t, A0=1−lα=t(1−tlr), and q=|b|/P∈[0,1). The [noise-elimination proof](DD_UNCUT_GAMMA_SIGN_ARCSINE_EXACT_ELIMINATION.md) gives the noise-resolved Wick mark
  M_σ=(2/π)[A0 atan z0 + l z0 L0/(1+z0²)],
with z0 having sign b, |atan z0|≤arcsin q, L0<0 and −L0≤3α. The angle geometry yields strictly better caps than the previous chords:
  bare magnitude ≤ A0 q (16+9q²)/25,
  Wick magnitude ≤ (48/25) lα q (1−q²/2).
For the bare cap expand arcsin q/q in its nonnegative even power series: all nonconstant powers are ≤q² on [0,1], so (2/π)arcsin q≤q[(2/π)+(1−2/π)q²]≤q[(16+9q²)/25] using π>25/8. For the Wick cap, since θ=|atan z0|≤arcsin q, use |z0|/(1+z0²)=sinθ cosθ. On q≤1/√2 its maximum in that interval is ≤q√(1−q²)≤q(1−q²/2). On q≥1/√2 its maximum is at most 1/2, and the concave function q(1−q²/2) is at least 1/2 on that interval by its endpoints. Multiply by 6/π<48/25. Both caps hold for every noise value and survive its positive law. The sign split remains exact: on b≥0 positive contribution is bounded by the bare cap and negative by Wick; on b<0 the roles reverse.

## Small exact corner replay for the tighter constant gaps

Use the native positive kernel upper and coordinates y=t r/(1+t²r)∈(0,1), z=√l∈(0,1) from the original sign certificate. Put D=1+z²(4y−1), R0=(1−y)/(1−y+z²y), Q=z²y/[1−y+z²(2y−1)]. Then q=(1−z²)|1−2y|/D. The two integral majorants per covariance half are now
  bare: (5/6) [(1−z²)/D] y(1−y)|1−2y| R0^(3/2)(1−√Q) ·(16+9q²)/25,
  Wick: (5/3) [z²y/D]|1−2y| R0^(3/2)(1−√Q) ·(24/25)(1−q²/2).
These are precisely the previous positive comparator integrands with additional factors ≤1, calculated before taking corner bounds.

Use identical 32×32 rational subdivisions on y≤1/2 or y≥1/2 and z∈[0,1]. The q-dependent factors are bounded sharply by monotonicity: q decreases in z; in y it decreases on the left half and increases on the right half. Thus use the appropriate upper q corner for bare and lower q corner for Wick. The bare first bracket decreases both variables, y(1−y) increases on the left half/decreases on the right, and |1−2y| has its standard monotonicity. Wick first bracket increases both; R0 decreases both and Q increases both in either branch. Corner products use exact rational square-root rounding, with no possible singular-corner evaluation (the monotone denominator ratios use safe corners). The executed exact integer replay below gives the following rational strict uppers in units 10^(−6):
                 b≥0     b<0
  bare           11347   4819
  Wick           11239   3205
Therefore −16058/10^6<J<14552/10^6. With the exact active constant E=5/126, the named normalized positive margins are now
  E−2J>0.01057, E+2J>0.00756.
This improves the old conservative 0.00088,0.00072 margins by preserving the actual angular factors rather than dropping them to chords. No larger native grid is needed.

## Width losses for the same original tents

Use the already validated one-sided covariance width comparators from the [moderate-width proof](DD_UNCUT_ORIGINAL_TENTS_MODERATE_GAUSSIAN_CERTIFICATE.md). They were derived independently of the old constant gap, so improving that gap does not change their assumptions. In their notation the normalized tent loss is at most
  [A_±(7/200)+B_±(7/400+269/12000+(7/200)log d)]/d²,  d=L/A,
with
  A_−=4(5/126)+8(0.012887+0.035378),
  B_−=5/27+2[(16/9)0.016394+(320/81)0.035748],
  A_+=4(5/126)+8(0.025205+0.003626),
  B_+=5/27+2[(16/9)0.040409+(320/81)0.010679].
These are exact rational outer bounds from the original width replay; the new tighter constant caps need not be reused in these loss constants (they would only improve the result). At d=5/2 the near-tail inequality applies since R=|x0|/L≤1/5<1/2, and log d<1 follows from e>1+1+1/2+1/6. The loss bound is decreasing for d≥5/2. Exact substitution gives loss <0.00936 for minus and <0.00714 for plus, which leave normalized positive margins >0.00121 and >0.00042, respectively. Multiply by the original exterior mass 5/48 for the actual tent responses. Thus the conclusion is an interval of finite widths with exact margins, not interpolation from the constant endpoint or a sampled-width plot.

## Exact directed replay

```javascript
const S=10000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}

function run(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let b1num,b1den,b2num,b2den,cnum,cden;
  if(wick){
    b1num=Z*Z*Y; b1den=2n*(n*n*n+Z*Z*(2n*Y-n));
    b2num=which===0?n-y:Y-n; b2den=n;
    let yy=which===0?Y:y,T=n*n-Z*Z, qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*Z*Z*yy;
    cnum=24n*(2n*qd*qd-qn*qn); cden=50n*qd*qd;
  }else{
    b1num=(n*n-z*z)*n; b1den=n*n*n+z*z*(2n*y-n);
    let yy=which===0?Y:y;
    b2num=yy*(2n*n-yy)*(which===0?n-y:Y-n); b2den=4n*n*n*n;
    yy=which===0?y:Y;
    let T=n*n-z*z,qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*z*z*yy;
    cnum=16n*qd*qd+9n*qn*qn; cden=25n*qd*qd;
  }
  total+=ceil(b1num*b2num*A_num*AH*(S-QL)*cnum,b1den*b2den*A_den*S*cden);
 }
 let den=(wick?6n:12n)*S*n*n, num=5n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

const BP=run(32,0,0), BN=run(32,1,0), WP=run(32,0,1), WN=run(32,1,1);
for(const [x,u] of [[BP,11347n],[BN,4819n],[WP,11239n],[WN,3205n]]) {
 if(BigInt(x.upper_num)*1000000n>=u*BigInt(x.upper_den))throw Error("angular majorant");
}
const f=(a,b=1n)=>[a,b], mul=(x,y)=>[x[0]*y[0],x[1]*y[1]], add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
function loss(m,b,w){
 let A=add(f(20n,126n),f(8n*m,1000000n));
 let B=add(f(5n,27n),add(f(32n*b,9n*1000000n),f(640n*w,81n*1000000n)));
 return mul(f(4n,25n),add(mul(A,f(7n,200n)),mul(B,add(f(7n,400n),add(f(269n,12000n),f(7n,200n))))));
}
if(!lt(loss(48265n,16394n,35748n),f(936n,100000n)))throw Error("minus width loss");
if(!lt(loss(28831n,40409n,10679n),f(714n,100000n)))throw Error("plus width loss");
if(!lt(f(1057n,100000n),add(f(5n,126n),f(-29104n,1000000n))))throw Error("minus constant gap");
if(!lt(f(756n,100000n),add(f(5n,126n),f(-32116n,1000000n))))throw Error("plus constant gap");
console.log({BP,BN,WP,WN});
```
