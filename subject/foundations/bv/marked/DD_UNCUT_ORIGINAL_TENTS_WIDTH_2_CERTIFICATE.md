# Both original physical DD tents are signed for every finite width L≥(7/4)A

Take the original exterior tents f0=tent_(A/2), g=tent_A, original zero-centered old1 Gaussian exp[−(x1/L)^2], and the same two actual named DD labels as DD_UNCUT_ORIGINAL_TENTS_WIDTH_5_OVER_2_CERTIFICATE.md. The full uncut response of each has its strictly positive active orientation for **every L≥2A**. This uses a new radial-Gamma tail cap that accounts for local width weighting and sharpens the loss on each covariance sector. No extrapolation to L=A, narrow limits, or a crossover is made.

The exact constant-marker normalized gaps remain O_−(0)>0.01057 and O_+(0)>0.00756. We bound one-sided loss under Gaussian width damping; all source factors and the tent exterior normalization are as in the earlier proofs.

## Width-sensitive radial Gamma cap within the signed fold

Take v=|y/x|≤v0=9/20. In the folded ratio density the ear amplitude is the **sum** fλ((1+v)|x|)+fλ((1−v)|x|). Its absolute Gaussian difference is an integral over the segment between the two sign-paired precisions: e^(−k_lo x²/c)−e^(−k_hi x²/c)=(x²/c)∫_(k_lo)^(k_hi) e^(−k x²/c)dk, with c=8 mixed and c=1 active. Thus the radial weight |x| dx times the precision difference has x²=c Z/k with Z~Gamma(m,1), m=2 for bare or m=3 for the extra x² Wick weight. This keeps the positive precision segment and its exact integral; only the relative ear cap is tightened.

At any precision on the segment each ear factor has the form √[Z/(Z+a p)], p~Gamma(4,1). For the mixed chart a=k r/[(1±v)²(1+t²r)], and k≥(1−v)²[(2−t)²+1/r] ensures a≥(1−v)²/(1±v)². The active chart analog uses a=k/[(1±v)²(1+h)] and the identical lower, since k≥(1−v)²(1+h). So the first ear has a≥a0=(11/29)²=121/841 and the second a≥1. Conditional on p, the function √[Z/(Z+ap)] is concave in Z and bounded above in expectation by √[m/(m+ap)]. Also 1−√[m/(m+ap)]≥ap/[2(m+ap)], and Cauchy gives E[p/(m+ap)]≥(E p)²/E[p(m+ap)]=4/(m+5a). Thus replacing the previous crude cap 2 on the summed ear amplitude by 2 F_m is valid throughout this tail, where
  F_m=1−a0/(m+5a0)−1/(m+5),   m=2,3.
The sign of the spectral folded branch and the positive precision-segment representation ensure these factors can multiply the existing bare/Wick density majorants, without discarding any favorable-signed part prematurely.

## Tighter total adverse masses, and width loss with exact fourth tent moment

Use the same b-sign classification: loss for the minus label uses mixed Wick on b≥0 and bare on b<0; plus uses the opposite. The new angle caps from DD_UNCUT_ORIGINAL_TENTS_WIDTH_5_OVER_2_CERTIFICATE.md also apply to the *individual* bare/Wick total masses: bare ≤ q(16+9q²)/25 without the A0 factor when bounding bare alone, and Wick ≤(48/25)lα q(1−q²/2), q=|b|/P. On the previous positive native total-mass integrands, insert these factors using the exact q corners, no new subdivision. The 32×32 integer replay gives bare masses <0.018839 (b≥0), <0.027650 (b<0); the previously executed same-size angle replay gives Wick masses <0.011239 and <0.003205. Thus the total adverse mixed masses are <0.038889 (minus) and <0.022044 (plus).

For the folded v tail use the exact same C0,C2 integrated bounds from the moderate-width replay, but multiply bare by F2 and Wick by F3; likewise the active tail (5/48)v/(1−v²)^2 gains F2. In units 10^(−6), the adverse bare, Wick tail coefficients are (16394,35748) for minus and (40409,10679) for plus. Thus their total named v-density bound on v≤v0 is C_± v, where
  C_±=[(5/48+2 c_b) F2]/(1−v0²)^2 + 2c_w F3(1+v0²)/(1−v0²)^4.
The complementary target already has w=1/v≤1/v0, so bound its loss by R² M_±/v0² with M_±=5/126+2 times the respective adverse mass, using positivity of the active ratio measure.

There is an elementary improvement of the tail loss integral itself. For s≥0,
  1−e^(−s)≤min(1,s/(1+s/2)):
for s<2 expand the elementary positive atanh series to compare e^(−s) with (1−s/2)/(1+s/2), and for s≥2 it is automatic. Splitting at v=R/√2 and integrating v times this cap up to v0 gives
  tail loss ≤ C_± R²[log(v0/R)+1/4+R²/(4v0²)]
whenever R/√2≤v0, after log(1+x)≤x. This keeps the true fourth-moment correction rather than using R_max for it.

Now put d=L/A. Original tent normalization gives moments m2=E[(x0/A)²]=7/200, m4=E[(x0/A)^4]=9/2800, mlog=E[(x0/A)² log(A/(2|x0|))]=269/12000. The normalized one-sided loss is at most
  {M_± m2/v0² + C_±[mlog+m2(1/4+log(2v0 d))]}/d² + C_± m4/(4 v0² d^4).
It decreases for d≥2 by differentiation (the constant mlog>m2/4 already suffices with the nonnegative log). At d=2 use exact log(9/5)<3/5 by the positive exponential Taylor terms through degree three, and the exact rational replay gives loss <0.00974 for minus and <0.00744 for plus. These are smaller than the respective strict constant gaps, leaving normalized positive margins >0.00083 and >0.00012 at every d≥2. Multiply by the genuine original tent mass 5/48. All native times remain uncut; this is a full interval theorem, not sign interpolation from a few L sample points.

The accompanying DD_UNCUT_ORIGINAL_TENTS_WIDTH_2_REPLAY.js computes the two tighter bare total caps by exact BigInt monotone low/high covariance rectangles, hard-codes only the respective previously certified positive outer bounds, and checks the Gamma and loss arithmetic exactly. Existing angle and tail replays remain dependencies for their tabulated outer constants. No Gaussian numerical quadrature is used.

## Further improvement to L≥(7/4)A by preserving adverse mass

The preceding generic split bounded the v>w0 part by the whole adverse mass and then independently paid the near tail. That overcounts mass. Let ν be the **positive total adverse measure** (active plus twice the designated mixed sectors for that named sign), with total mass at most M, and density at most C v on 0≤v≤v0. Both M,C were bounded above in the previous section; they are the corresponding outer rational bounds, not signed masses. For the decreasing function g_R(v)=1−exp(−R²/v²), subtract its value at v0 before using the density bound:
  ∫g_R dν≤M g_R(v0)+∫₀^(v0) C v[g_R(v)−g_R(v0)]dv.
The right hand side is itself the integral against the positive explicit comparator measure C v dv on [0,v0] plus an atom M−C v0²/2 at v0; that mass is positive by the exact arithmetic below for both labels. Hence the upper loss is automatically decreasing with L pointwise in the exterior x0. This precisely retains the already-counted mass and avoids a separate monotonicity assumption on the named signed profile.

At d=7/4, use g_R(v0)≤a−a²/2+a³/6 with a=R²/v0² (Taylor with the signed remainder for e^(−a)), and the previous tail upper C R²[log(v0/R)+1/4+R²/(4v0²)]. The atom contributes its positive mass times the stated cubic bound. For the exterior tents the next exact moment is m6=E[(x0/A)^6]=11/26880; integrate the tent polynomial as before. The logarithmic term at this representative d uses log(2v0d)=log(63/40)<23/50, by the positive exponential terms through degree three. Thus at d0=7/4 a certified loss, in notation m2,m4,m6,mlog of the previous section, is
  (M−C v0²/2) [m2/(d0² v0²)−m4/(2d0⁴v0⁴)+m6/(6d0⁶v0⁶)]
  + C{[mlog+m2(1/4+23/50)]/d0² + m4/(4v0²d0⁴)}.
It is less than 0.00988 for minus and 0.00743 for plus by the exact rational replay DD_UNCUT_ORIGINAL_TENTS_WIDTH_7_OVER_4_REPLAY.js. The positive constant-profile margins >0.01057 and >0.00756 therefore dominate both. Positivity of the comparator measure extends the bound to every larger d. **Both original named tent signs are certified for all finite L≥(7/4)A**, improving L≥2A without another time grid. No narrower-width or natural crossover sign is asserted.

## Exact directed replays

Run the two blocks separately.

### DD_UNCUT_ORIGINAL_TENTS_WIDTH_2_REPLAY.js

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
  let yy=which===0?y:Y, T=n*n-z*z, qn=T*(which===0?n-yy:yy-n),qd=T*n+2n*z*z*yy;
  total+=ceil(b1num*b2num*A_num*AH*(S-QL)*(16n*qd*qd+9n*qn*qn),b1den*b2den*A_den*S*25n*qd*qd);
 }
 let den=12n*S*n*n, num=5n*total;
 return {n:n0,which,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

const p0=runBare(32,0),p1=runBare(32,1);
for(const [p,u] of [[p0,18839n],[p1,27650n]])if(BigInt(p.upper_num)*1000000n>=u*BigInt(p.upper_den))throw Error("angular mass cap");
const f=(a,b=1n)=>[a,b], add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],sub=(x,y)=>add(x,[-y[0],y[1]]),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],sq=x=>mul(x,x),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
let v=f(9n,20n),v2=sq(v),vcomp=sub(f(1n),v2),a0=f(121n,841n);
function cap(k){return sub(sub(f(1n),div(a0,add(f(k),mul(f(5n),a0)))),f(1n,k+5n));}
let fb=cap(2n),fw=cap(3n);
let M2=f(7n,200n),Mlog=f(269n,12000n),M4=f(9n,2800n);
let fourth=mul(f(24n,5n),add(sub(f(1n,160n),f(3n,384n)),f(2n,896n)));
if(lt(fourth,M4)||lt(M4,fourth))throw Error("tent fourth moment");
let x=f(3n,5n),p=f(1n),exp3=f(1n);
for(let i=1n;i<=3n;i++){p=mul(p,div(x,f(i)));exp3=add(exp3,p);}
if(!lt(f(9n,5n),exp3))throw Error("log upper");
function loss(m,bc,wc){
 const A=div(add(f(5n,126n),f(2n*m,1000000n)),v2);
 let B=div(mul(add(f(5n,48n),f(2n*bc,1000000n)),fb),sq(vcomp));
 B=add(B,div(mul(mul(f(2n*wc,1000000n),fw),add(f(1n),v2)),sq(sq(vcomp))));
 return add(mul(f(1n,4n),add(mul(A,M2),mul(B,add(Mlog,mul(M2,f(17n,20n)))))),div(mul(B,M4),mul(f(64n),v2)));
}
if(!lt(loss(38889n,16394n,35748n),f(974n,100000n)))throw Error("minus loss");
if(!lt(loss(22044n,40409n,10679n),f(744n,100000n)))throw Error("plus loss");
console.log("Both original tent cutoff-free signs certified for L>=2A.");
```

### DD_UNCUT_ORIGINAL_TENTS_WIDTH_7_OVER_4_REPLAY.js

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
  let yy=which===0?y:Y, T=n*n-z*z, qn=T*(which===0?n-yy:yy-n),qd=T*n+2n*z*z*yy;
  total+=ceil(b1num*b2num*A_num*AH*(S-QL)*(16n*qd*qd+9n*qn*qn),b1den*b2den*A_den*S*25n*qd*qd);
 }
 let den=12n*S*n*n, num=5n*total;
 return {n:n0,which,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

const p0=runBare(32,0),p1=runBare(32,1);
for(const [p,u] of [[p0,18839n],[p1,27650n]])if(BigInt(p.upper_num)*1000000n>=u*BigInt(p.upper_den))throw Error("angular mass cap");
const f=(a,b=1n)=>[a,b], add=(x,y)=>[x[0]*y[1]+y[0]*x[1],x[1]*y[1]],sub=(x,y)=>add(x,[-y[0],y[1]]),mul=(x,y)=>[x[0]*y[0],x[1]*y[1]],div=(x,y)=>[x[0]*y[1],x[1]*y[0]],sq=x=>mul(x,x),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
let v=f(9n,20n),v2=sq(v),vcomp=sub(f(1n),v2),a0=f(121n,841n);
function cap(k){return sub(sub(f(1n),div(a0,add(f(k),mul(f(5n),a0)))),f(1n,k+5n));}
let fb=cap(2n),fw=cap(3n);
let M2=f(7n,200n),Mlog=f(269n,12000n),M4=f(9n,2800n);
let fourth=mul(f(24n,5n),add(sub(f(1n,160n),f(3n,384n)),f(2n,896n)));
if(lt(fourth,M4)||lt(M4,fourth))throw Error("tent fourth moment");
let x=f(3n,5n),p=f(1n),exp3=f(1n);
for(let i=1n;i<=3n;i++){p=mul(p,div(x,f(i)));exp3=add(exp3,p);}
if(!lt(f(9n,5n),exp3))throw Error("log upper");
function loss(m,bc,wc){
 const A=div(add(f(5n,126n),f(2n*m,1000000n)),v2);
 let B=div(mul(add(f(5n,48n),f(2n*bc,1000000n)),fb),sq(vcomp));
 B=add(B,div(mul(mul(f(2n*wc,1000000n),fw),add(f(1n),v2)),sq(sq(vcomp))));
 return add(mul(f(1n,4n),add(mul(A,M2),mul(B,add(Mlog,mul(M2,f(17n,20n)))))),div(mul(B,M4),mul(f(64n),v2)));
}
if(!lt(loss(38889n,16394n,35748n),f(974n,100000n)))throw Error("minus loss");
if(!lt(loss(22044n,40409n,10679n),f(744n,100000n)))throw Error("plus loss");
console.log("Both original tent cutoff-free signs certified for L>=2A.");

{
const d0=f(7n,4n), R2=div(f(1n),sq(d0)), M2=f(7n,200n), M4=f(9n,2800n), ML=f(269n,12000n);
const M6=mul(f(24n,5n),add(sub(f(1n,896n),f(3n,2048n)),f(1n,2304n)));
if(lt(M6,f(11n,26880n))||lt(f(11n,26880n),M6))throw Error("tent sixth moment");
let ex=f(1n),p6=f(1n);
for(let i=1n;i<=3n;i++){p6=mul(p6,f(23n,50n*i));ex=add(ex,p6);}
if(!lt(f(63n,40n),ex))throw Error("log(63/40) bracket");
function preserve(m,b,w){
 const MM=add(f(5n,126n),f(2n*m,1000000n));
 let C=div(mul(add(f(5n,48n),f(2n*b,1000000n)),fb),sq(vcomp));
 C=add(C,div(mul(mul(f(2n*w,1000000n),fw),add(f(1n),v2)),sq(sq(vcomp))));
 const atom=sub(MM,mul(f(1n,2n),mul(C,v2)));
 if(!lt(f(0n),atom))throw Error("comparator atom must be positive");
 const a=div(R2,v2);
 const atomterm=mul(atom,add(sub(mul(M2,a),mul(f(1n,2n),mul(M4,sq(a)))),mul(f(1n,6n),mul(M6,mul(sq(a),a)))));
 const tailterm=mul(C,add(mul(R2,add(ML,mul(M2,f(71n,100n)))),div(mul(M4,sq(R2)),mul(f(4n),v2))));
 return add(atomterm,tailterm);
}
if(!lt(preserve(38889n,16394n,35748n),f(988n,100000n)))throw Error("minus 7/4 width loss");
if(!lt(preserve(22044n,40409n,10679n),f(743n,100000n)))throw Error("plus 7/4 width loss");
console.log("Both original tent cutoff-free signs certified for L>=7A/4.");
}
```
