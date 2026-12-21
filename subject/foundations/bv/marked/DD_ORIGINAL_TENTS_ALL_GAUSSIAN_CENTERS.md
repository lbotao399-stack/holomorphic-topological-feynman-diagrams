# All centers and all widths for the two original physical DD tent amplitudes

**Theorem.** Keep the original exterior tents, all native conductance integrations, and either actual compensated DD label:
* E−2J: core (N,D,N,D,D,N), DD ears, exterior (N,N,D);
* E+2J: core (N,N,D,N,N,N), DD ears, exterior (N,N,D).

For **every A,L>0 and every real center ξ** of the old1 Gaussian exp[−((x1−ξ)/L)^2], the physically normalized amplitude is strictly positive in the calibrated active orientation. In particular neither of these two actual profiles has a center-induced crossover. Exterior reversal retains the opposite signs by the established parity rule. This does not assert positivity for other named boundary labels. The proof uses directed finite calculations and exact positive comparison, not a scan of shifted signs.

## Positive tail ordering is sufficient

Let f_±(w) be the signed folded density in w=|x1/x0| before multiplication by 5/48 and the old1/exterior attenuation. Put ν_±(dw)=f_±(w)dw/w and T_±(W)=ν_±([W,∞)). This is a finite signed measure by the existing inverse absolute bounds. We establish:
  T_±(W)>35/10^6 for 0<W≤1;
  T_±(W)>1/(750 W³) for W≥1.
(The two lower bounds at W=1 are compatible; use either.)

The shifted normalized Gaussian/exterior multiplier divided by L/A is C H(w)/w, C=(12/5)√π, with
  H(w)=E[p(d|Z+a|/w)], d=L/A, a=ξ/L, Z~N(0,1/2),
where p(s)=(1−2s)(1−s) on [0,1/2], zero beyond. This follows by simultaneous real reflection and the original physical substitutions. Since p is nonnegative decreasing, H is increasing in w, continuous, H(0)=0 and H(∞)=1. Stieltjes/Fubini for finite signed ν gives ∫H dν=∫ T(W)dH(W)>0. Explicitly, use H(w)=∫_(0,w]dH(W); the measure dH has unit mass on positive finite W. There is no use of monotonicity of the signed amplitude itself.

## Active reciprocal Jensen lower

Use reciprocal physical ratio r=1/w∈[0,1] and the paired active native covariance q∈[0,1] with law (5/24)q dq. Its bare angular marginal is 5/(96 w³) for w≥1 (exact identity of DD_ORIGINAL_TENTS_NARROW_DISPLACEMENT_ELLIPSE.md). After positive precision interpolation the radial squared amplitude has Gamma shape 2, and normalized precision b is interpolated between 1+r²−2qr and 1+r²+2qr with b^−2 weighting. The combined q and interpolation mean precision is **exactly**
  E[b]=1−r²/3.
For proof set A0=1+r², D=A0²−4q²r². The denominator of this mean, ignoring common factors, is
  J2=∫₀¹ q²√(1−q²) (1/2)∫₋₁¹ (A0+2qr s)^−2 ds dq
    =∫₀¹ q²√(1−q²)/D dq =π/16.
The numerator J1 substitutes exponent −1. Integrating the resulting (4qr)^−1 log[(A0+2qr)/(A0−2qr)] by parts in q gives
  J1=(A0/3)∫₀¹ (1−q²)^(3/2)/D dq
    =(A0/3)[π/(4 A0)−π/16],
where the integral of √(1−q²)/D follows by q=sin θ and tan θ. Thus J1/J2=(3−r²)/3. At r=0 or 1 use the corresponding limits.

At fixed b the two ears have Gamma expectations F_2(b/(1±r)^2), with F_2(a)=F_2(1) E[(1+(a−1)U)^−1/2], U~Beta(4,5/2), F_2(1)=128/231. First apply Jensen in the normalized b law, then in U of mean 8/13, both to convex inverse square roots. This gives the explicit lower
  L_E(r)=[5/(96)] (128/231) [
     (1+r)/sqrt(1+(10/13)r+(7/39)r²)
    +(1−r)/sqrt(1−(10/13)r+(7/39)r²)] ≤ w³ f_E(w).
The dedicated active-tail replay uses positive directed lower boxes on r∈[0,1] (256 subintervals) to obtain ∫₀¹ r² L_E(r)dr >.016017. In each r cell use lower numerator, upper positive denominator (convex quadratic maxima at endpoints), and exact r² integral. This proves active inverse tail at W=1 >.016017. For W≤1 it still holds by active positivity, whereas either mixed-adverse tail ≤ its entire inverse mass, <.007991 or <.007668. Consequently signed T_±(W)>.016017−2(.007991)=35/10^6 for 0<W≤1.

## Complete reciprocal density enclosure at w≥1

Use mixed d_g=√(Var x/Var y), ℓ=l Var x, q=|standardized covariance|, and u=d_g r. Let D0(u)=(1+u²)^2−4q²u². The conditional nonnegative density prefactors for w³ times the folded bare / Wick pieces are
  4 q sqrt(1−q²) d_g²/[π D0(u)],
  16 ℓ q(1−q²)^(3/2) d_g²(1+u²)/[π D0(u)^2].
For each native shape support interval and r interval enclose this pointwise, using D0=(u²+1−2q²)^2+1−(1−2q²)^2 and maximizing the q-prefactors over the entire q interval through the clipped critical q²=1/2 and 1/4. The actual positive native K uses the already proved 12-step conditional phase cap.

In the positive precision interpolation the smaller reciprocal ear is bounded by min(F_m(1),H_m(1−r)), H_m=(α/(2√R))(15π/64 or 75π/256 for bare or Wick respectively), with native R the Gaussian covariance time variable and α=Var x. The larger ear is bounded by min(1,F_m(1)(1+r)/(1−r)), using the established residual precision bound and Gamma scaling. On the bare-adverse branch subtract the mandatory Wick fraction by multiplying by (1−16l/k_max)_+; on the Wick-adverse branch subtract the mandatory bare fraction by (1−k_min/(20l))_+. Here viable k extrema on an r-box with upper r_b come from the physical precisions
  k_max=((2−t)+t r_b)^2+(1+r_b)^2/R,
  k_min=((2−t)−t r_b)^2+(1−r_b)^2/R.
Use their directed native-corner uppers or lowers as appropriate. These follow from the Gamma(2) weighted increasing ear (mean X²≥16/k) and Gamma(5/2) upper moment under decreasing ear divided by radius (mean X²≤20/k). The two labels use opposite covariance halves. Avoiding cancellation before the interval comparison is essential; the former bound on independent unsigned pieces is much weaker.

### Omitted native strip bound

For all 0≤r≤1, D0≥(1−q²)(1+u²)^2, each ear sum is ≤2, d_g≤1, ℓ≤1, and 1−q²≥4y(1−y) in native (z,y) coordinates. Therefore the conditional sum of either adverse prefactor is bounded by 20/[π√(y(1−y))]. Multiply by K≤(5/6)(1−y). Exclusion of z≤δ and z≥1−δ contributes at most 50δ/3 by the exact beta integral of √((1−y)/y). For y≤δ, split at z=1−√δ: on the lower z region t≥√δ and K≤(5/6)y/√δ gives <4δ; its complement has width √δ and the crude bound costs <11δ. For y≥1−δ the cost is at most 4δ^(3/2). Their sum is strictly <33δ at δ=1/8192. No Gaussian or native tail is dropped.

### Directed comparison

The reciprocal replay uses δ=1/8192, four boxes per dyadic shell in each native half (9216 interior shape boxes), and 32 r intervals. Each row bounds L_E from below, and rigidly checks a rational floor for that value and rational ceilings on both of the directed mixed upper sums. Subtract twice the mixed ceiling plus twice 33δ in every row. Every row proves
  w³ f_±(w)> 1/250   for w≥1.
The smallest exact lower comparison margin is >.0047, with unrounded directed diagnostic minimum around .00473. Integrating this density lower against dw/w gives T_±(W)>1/(750W³) for W≥1. Thus the argument needs no sign claim for the pointwise direct density 0<w<1 at all. The centered, small-shift, broad-shift, and explicit far-shift estimates remain valid if quantitative margins in those regimes are desired.

Replay manifest: DD_ORIGINAL_TENTS_ALL_GAUSSIAN_CENTERS_ACTIVE_TAIL_REPLAY.js and DD_ORIGINAL_TENTS_ALL_GAUSSIAN_CENTERS_RECIPROCAL_DENSITY_REPLAY.js, plus the prior directed mixed adverse total bounds in DD_ORIGINAL_TENTS_MINUS_INVERSE_PHASE_REFINEMENT_REPLAY.js and DD_ORIGINAL_TENTS_PLUS_EAR_REFINEMENT_REPLAY.js. No exact algebra depends on the earlier experimental signed quadrature.


[Directed active-tail replay](DD_ORIGINAL_TENTS_ALL_GAUSSIAN_CENTERS_ACTIVE_TAIL_REPLAY.js) and [directed reciprocal-density replay](DD_ORIGINAL_TENTS_ALL_GAUSSIAN_CENTERS_RECIPROCAL_DENSITY_REPLAY.js) independently reproduce both strict comparison margins. They use no quadrature of the signed shifted response.
