# Elementary two-shape one-sided comparator for the actual inverse ratio

For the fully uncut named DD inverse moment m(−1/2), the remaining comparison for each physical label can be reduced to two positive native shape integrals with elementary radial/angle functions. This note does not yet certify the final sign. All convention and K_t(r) weights are the same as the original proven constant-sign certificate.

## A sharp simple pointwise inverse-ear envelope

Set a=|x|+|y|, b=||y|−|x||. If |x|≤|y|, the ear magnitude is fλ(a)−fλ(b). For 0<b<a, maximize over λ: its derivative is zero uniquely at λ=a^(2/3)b^(2/3)(a^(2/3)+b^(2/3)); the maximum is
  (a^(2/3)−b^(2/3))/sqrt(a^(4/3)+a^(2/3)b^(2/3)+b^(4/3)) ≤ (a−b)/(a+b).
At b=0 the inequality holds by the endpoint limit. To prove it, put c=(a/b)^(1/3), square, cancel the positive factors using c⁴+c²+1=(c⁶−1)/(c²−1), and reduce to (c+1)³(c³+1)≤(c²+c+1)³. The difference is 3c²(c+1)²−c³>0. Since (a−b)/(a+b)=|x/y| on this wedge, the inverse-weighted mark has magnitude ≤1 there. On |x|>|y| the bounded ear gives magnitude ≤2|y/x|. This is much tighter than the earlier universal four bound, and does not depend on λ or projective scale.

At each fixed mixed t,r the bare folded mark and the mark after multiplying by x² both have the sign of b0=Cov(x,y)=1−t(2−t)r, by independent sign pairing at fixed absolute endpoint magnitudes. Thus for J_inv (the actual mixed inverse moment), an **upper** uses only bare on b0≥0 plus absolute Wick on b0<0; a **lower** uses negatives of bare on b0<0 plus Wick on b0≥0. This sign split is valid with the inverse weight and uses no +1/2 Fubini.

## Explicit all-angle positive majorants

Write l=1−t, and w∈[0,1] for the smaller absolute endpoint ratio. In the direct wedge |x|≤|y| the two precisions are k_D,±=(t±(2−t)w)^2+(1∓w)^2/r; in the reciprocal wedge |y|≤|x| they are k_R,±=(2−t±tw)^2+(1∓w)^2/r. The centered real Gaussian density is (4π√r)^(-1)e^(−k X²/8) on either ratio line. Let Δ_j(k)=|k_+^(−j)−k_-^(−j)|. Exact radial integration under the previous inverse-ear caps gives conditional bare and Wick upper magnitudes
  B*(t,r)= [2/(π√r)]∫₀¹ [Δ_1(k_D)+2w Δ_1(k_R)] dw,
  T*(t,r)= [16 l/(π√r)]∫₀¹ [w² Δ_2(k_D)+2w Δ_2(k_R)] dw.
Indeed the difference of the two sign branches carries fixed sign b0, the Jacobian is |X|, and ∫|X|e^(−kX²/8)=8/k, ∫|X|³e^(−kX²/8)=64/k². The auxiliary Gamma law has disappeared entirely because the bounds were uniform in λ. Each difference Δ_j has a fixed sign on each shape and direct/reciprocal half (both k differences are 4w[t(2−t)−1/r]); the angular primitive is therefore a finite sum of elementary rational, log and arctan primitives of quadratics with strictly negative discriminant. In particular there need be no third native interval-grid axis. Potential loss near weak quadratics is handled by evaluating the difference before directed bounding, rather than subtracting unrelated outer absolute values.

The rigorous global brackets for the actual mixed inverse moment are
  −∫K_t(r)[1_{b0<0} B*+1_{b0≥0} T*]drdt ≤ J_inv
    ≤∫K_t(r)[1_{b0≥0} B*+1_{b0<0} T*]drdt.
The inner real, Gamma and angle integrations are thus finished at comparator level. The remaining integration is over only native t,r, with the sharp explicit K_t upper from the unit-width sign certificate. These positive integrals are finite by the prior full ratio control; a convenient alternative at extreme parameters is the earlier simple inverse-mark envelope rather than numerically subtracting close primitives. No asserted numerical values are used.

## Active lower with positive Taylor coefficients under the true paired law

At fixed h after pairing with 1/h, let q=|T/S| on 0<q<1. Sign averaging and (f(a)−f(qa))≥0 give the lower inverse ear factor (1−q)/(1+q) f(a), a=|S|. The swapped Gaussian densities on this wedge have precisions k1=h+q² and k2=1+hq². Thus active inverse moment E_inv is bounded below by
  (5/(6π))∫₀¹∫₀¹ √h (1−h²)/(1+h)^4 · (1−q)/(1+q)
     · [F(k1/(1+h))/k1 − F(k2/(1+h))/k2] dq dh,
with F the Beta(4,1) Gamma average from the local height proof. Its positive Taylor expansion at one may be truncated **term by term in the difference**: write ξ=(1−q²)/(1+h); each coefficient times ξ^j is multiplied by [1/k1−h^j/k2]≥0. The actual named E+2J narrow-leading sign would follow from this active lower exceeding twice the left-hand adverse comparator above, not by extrapolation from the known L=A sign. This comparison is open in this note. The other named E−2J requires the opposite, generally larger, adverse comparator.

## Exact active lower replay and explicit angular primitives

The active Taylor comparator can itself be certified without any Gamma quadrature. Put h=u². With ξ=(1−q²)/(1+h), coefficient c_j=(1/2)_j(4)_j/[j!(11/2)_j] and F(1)=128/315, the j-th nonnegative bracket is c_j ξ^j[(1−h)(1−q²)+(1−h^j)(h+q²)]/[(h+q²)(1+h q²)]. DD_UNCUT_INVERSE_ACTIVE_POSITIVE_LOWER_REPLAY.js takes rational lower corners separately in every nonnegative factor (upper denominators), sums j=0 through 16, and floors each contribution in 10^−25 units over the 128² square. The prefactor uses π<22/7. It certifies E_inv>24/1000. A further independent positive term is available from the exact sign-averaged active inverse ear: for 0<q<1 it exceeds (1−q)/(1+q) f(a)+[2q/(1+q)] a f'(a), since f' decreases on positive arguments. For the second term, write the Gaussian radial difference as (k2−k1)a²∫exp(−k a²) along the linear precision segment. A Gamma(2,1) half-power bound gives E[(Z^(1/2)×a_0 p)/(Z+a_0 p)^(3/2)]≥a_0(1024/3003) when a_0=k/(1+h)≤1, by replacing its denominator by (Z+p) and using the Beta(2,4) integral. Thus this adds to the previous active lower the explicit positive rational integral with factor [2q/(1+q)] [1024/(3003(1+h))] · 2(k2−k1)/(k1+k2) inside the same √h native prefactor, using log(k2/k1)≥2(k2−k1)/(k2+k1).

For the mixed angular comparators all required primitives can be written directly. If k(w)=a w²+2d w+c and δ=ac−d²>0, define I_j=∫w^j/k and H_j=∫w^j/k². Then I0=atan((aw+d)/√δ)/√δ, I1=log(k)/(2a)−d I0/a, H0=(aw+d)/(2δ k)+a I0/(2δ), H1=−1/(2a k)−d H0/a, H2=(I0−2d H1−c H0)/a. The direct and reciprocal integrals B*,T* only use these five primitives. The two opposite-sign inverse narrow problem is therefore reduced to active positive Beta/Taylor arithmetic and two explicit positive **two-dimensional** native shape comparators, with no hidden angular/Gamma numerical dimension. The outcome still requires a certified complete shape bound below half the active lower.


## Directed integer replays for the two disjoint positive active contributions

```javascript
const S=10n**25n;
function active(N,J){let n=BigInt(N),d=n*n,total=0n;
for(let i=0n;i<n;i++)for(let k=0n;k<n;k++){
 let hl=i*i,hh=(i+1n)**2n,ql=k*k,qh=(k+1n)**2n;
 let k1H=hh+qh,k2H=d*d+hh*qh,k1L=hl+ql;
 let basisNum=hl*(d*d-hh*hh)*(n-k-1n)*d**4n;
 let basisDen=(d+hh)**4n*(n+k+1n)*k1H*k2H;
 let cN=1n,cD=1n,basePowN=1n,basePowD=1n,powH=1n,powD=1n;
 for(let j=0n;j<=BigInt(J);j++){
  if(j){cN*= (2n*j-1n)*(j+3n);cD*=j*(2n*j+9n);basePowN*=d-qh;basePowD*=d+hh;powH*=hh;powD*=d;}
  let aN=(d-hh)*(d-qh)*powD+d*(powD-powH)*k1L,aD=d*d*powD;
  total+=(basisNum*cN*basePowN*aN*S)/(basisDen*cD*basePowD*aD);
 }
}
let num=total*35n*128n,den=S*n*n*66n*315n;
return {N,J,total:String(total),num:String(num),den:String(den),bound:Number(num)/Number(den)};
}
const r=active(128,16);
if(BigInt(r.num)*1000n<=24n*BigInt(r.den))throw Error("active inverse lower");
console.log(r);
```

```javascript
const S=10n**18n;
function plus(N){let n=BigInt(N),d=n*n,total=0n;
for(let i=0n;i<n;i++)for(let j=0n;j<n;j++){
 let hl=i*i,hh=(i+1n)**2n,qh=(j+1n)**2n;
 let num=hl*(d*d-hh*hh)*2n*j*2n*(d-hh)*(d-qh)*d*d;
 let den=(d+hh)**5n*(n+j+1n)*(d+hh)*(d+qh);
 total+=num*S/den;
}
let num=total*35n*1024n,den=S*n*n*66n*3003n;
return {N,total:String(total),num:String(num),den:String(den),bound:Number(num)/Number(den)};
}
const R=plus(128); if(BigInt(R.num)*1000000n<=2178n*BigInt(R.den))throw Error("extra active lower");console.log(R);
```
