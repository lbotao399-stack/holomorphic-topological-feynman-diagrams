# Noise propagation for the two actual plateau scans

Use the fixed passive-outer theta graph and two normalized simultaneous-mixture scans of SIMPLE_THETA_TWO_SIMULTANEOUS_PLATEAU_PROBES.md. Both broad unknowns are even continuous valued in [0,1], with h(0)=g(0)=1/2. The known plateau references, annulus, hol sources and boundary labels are unchanged. Below measurement error means additive error in the exact normalized cutoff-removed anchor-scan response; this is not a model of finite cutoff bias or discretization. All sign-dependent constants are calibrated in the two plateau channels.

Let (T_u h=K_A(h,p_A)), (T_v g=K_A(q_A,g)). Each is a signed nonzero scalar (c_j) times (I-P_j), with a positive probability average P_j supported in s∈[η,ρ]⊂(0,1). For scan errors (e_+,e_-), write their sum and difference as (e_s=e_++e_-), (e_d=e_+-e_-). These combinations may be estimated separately; in particular correlated common-mode noise need not be counted twice. The original exact data combinations are
$$
 Y_++Y_-=\frac{\varepsilon}{1+\varepsilon} T_u h,qquad
 (1+\varepsilon)(Y_+-Y_-)= T_v g+\varepsilon K(h,g).
$$

## Weighted sup propagation, including admissible clipping

For (0<p<1) use the centered norm (|f|_p=\sup_{A>0}|f(A)|/A^p). This is anchored to a scale (or to a fixed choice of length unit); it is not an unweighted log-translation-invariant norm. Let \(\beta_j=|c_j|(1-\rho^p)\). Then \(\|T_j^{-1}\|\le1/\beta_j\) on this centered space. Let (M_p) be the explicit absolute moment bound from the two-plateau proof, so that K(b,f) and K(f,b) have weighted norm ≤(M_p\|f\|_p) for every b∈[0,1]. Both bounds follow by placing the weighted factor in either term of the exact symmetric-in-norm singleton formula; no equality of the two individual orientations or kernels is needed.

If (e_s,e_d) have finite weighted norm, reconstruct the first centered profile by the plateau inverse and then project its values onto [0,1]. This clipping is a pointwise contraction relative to the true h and preserves the weighted error bound and origin normalization. For arbitrary continuous noise traces with the stated weighted bound, the estimate remains continuous at zero. We obtain
$$
 \|\widehat h-h\|_p\le\frac{1+\varepsilon}{\varepsilon\beta_u}\|e_s\|_p .
$$
For the second inversion use (T_v+\varepsilon K(\widehat h,\cdot)). Since the first estimate is bounded after clipping, this inverse has norm ≤(1/(\beta_v-\varepsilon M_p)) whenever \(\varepsilon M_p<\beta_v\). Subtract the true equation and use bounded true g on the cross term. The exact propagated error estimates are
$$
 \|\widehat g-g\|_p\le
 \frac{(1+\varepsilon)\|e_d\|_p+\varepsilon M_p\|\widehat h-h\|_p}{\beta_v-\varepsilon M_p}
 \le \frac{1+\varepsilon}{\beta_v-\varepsilon M_p}
 \left[\|e_d\|_p+\frac{M_p}{\beta_u}\|e_s\|_p\right].
$$
It may also be clipped afterward in this norm. The (1/\varepsilon) loss in h is unavoidable in this extraction, but cancels from the propagation into g. The stable second inverse needs true centered g to belong to the weighted space, for example g Hölder-p at zero; bounded h suffices for the perturbation. If h itself is not Hölder-p, its exact causal recovery still works, and an additive weighted-noise correction to it obeys the bound above; require h Hölder-p only if one wishes actual first-profile data, not merely their errors, to lie in the weighted space. These statements concern continuous admissible profiles and measured function-valued errors, not estimates of derivatives of the data.

## A scale-invariant replacement norm with one low-frequency loss

There is a genuinely log-translation-invariant conditional stability result. Put (H(t)=h(e^t)) and similarly G, and define (J) to have Fourier symbol (j(\xi)=i\xi/(1+i\xi)) (equivalently (JH=H-\int_0^\infty e^{-s}H(t-s)ds)). Use the seminorm (\|H\|_*=\|JH\|_{L^2(dt)}), modulo constants, with (t=\log A). It is invariant under rescaling the common coordinate and loses one derivative at low frequency, not at high frequency. Consider comparisons within the bounded physical class and assume centered profile differences in this energy class, or equivalently work on that completion for the linear second step with a fixed known bounded first profile. A log derivative in L² is sufficient but not required. Finiteness at t→−∞ alone does not place a function in this energy class at t→+∞.

The plateau multiplier is nowhere zero for real ξ≠0, has a simple zero at ξ=0 and a nonzero high-frequency limit. Thus
(b_j=\inf_{\xi\ne0}|\widehat T_j(\xi)|/|j(\xi)|>0).
For each fixed shift a, Fourier division gives the explicit translation bound
$$
 \|H(\cdot+a)-H\|_2\le3(1+|a|)\|H\|_* .
$$
The difference multiplier vanishes at zero, so this remains valid for bounded functions considered as distributions modulo constants, not only for log L² functions. The factor 3 follows by splitting |ξ|≤1 and |ξ|≥1 and using |exp(iξa)−1|≤min(2,|aξ|).

At fixed annulus point s, every still-passive profile enters by a signed multiplicative kernel (k_s(v)dv) of mass zero (constant passive profiles give exact split cancellation). Its absolute \(\int (1+|\log v|)|k_s(v)|dv\) is uniformly finite by the ±p erfc moments already proved. Insert (G(t+\log v)-G(t)) inside this kernel rather than G. The other occurrence of G is directly (G(t)-G(t+\log s)). The bounded h factors multiply these differences, so Minkowski and the shift estimate give
$$
 \|K(h,g)\|_{L^2(dt)}\le M_*\|G\|_*,\qquad
 \|K(h,g)\|_{L^2(dt)}\le M_*\|H\|_*
$$
when respectively the other profile is bounded in [0,1]. For example with W the absolute annulus weight, D0 the frozen uniform sup bound, and (Q=\sup_{s\in[\eta,\rho]}\int(1+|\log v|)|k_s(v)|dv\), one may take (M_*=3W[Q+D_0(1+|\log\eta|)]). All coefficients here are finite graph/calibration quantities, independent of profile oscillation. In particular no derivative bound on a **bounded** h is required for this perturbation estimate.

For two admissible bounded profile pairs whose measured trace differences are errors (e_s,e_d\in L^2(dt)), the same subtraction proof gives the pairwise bounds
$$
 \|\Delta H\|_*\le\frac{1+\varepsilon}{\varepsilon b_u}\|e_s\|_2,\qquad
 \|\Delta G\|_*\le\frac{1+\varepsilon}{b_v-\varepsilon M_*}
   \left[\|e_d\|_2+\frac{M_*}{b_u}\|e_s\|_2\right]
$$
for \(\varepsilon M_*<b_v\). Mixing may be decreased to satisfy both this bound and the weighted-sup one. In the first bound finite ΔH energy actually follows from the plateau equation and e_s∈L² because (j/\widehat T_u) extends across zero. For the second comparison, require finite ΔG energy or restrict inversion to the indicated completion. This is stability of admissible fits; pointwise clipping of an arbitrary noisy energy-space prediction is **not** claimed to be a contraction in the derivative-like seminorm. Given any bounded admissible estimate of h with that error, the second step is constructive in (Z=T_v g\in L²) by the same Neumann argument.

## No full unweighted scale-invariant inverse, even with smooth normalized profiles

There is no uniform inverse in log L∞ or log L² for the full profiles, even with uniform Hölder control at zero. To test one profile at a time, hold the other exactly equal to 1/2. Then the only data that distinguish the variable one are its pure plateau difference, up to known fixed multipliers; the nonlinear term is identically zero. Choose a nonzero smooth φ compactly supported in (1,2). Perturb a constant half-profile at log scale by (\epsilon_0\phi(t/n)) for the sup claim, or (\epsilon_0 n^{-1/2}\phi(t/n)) for the L² claim. The physical profiles are smooth even, constant near zero, between 0 and 1, and uniformly Hölder at zero (their changes are supported at x≥e^n). They are separated in the chosen full scale-invariant norm, while the plateau responses are O(1/n) by the averaged shift derivative estimate in that norm, since the probability shifts are bounded. Thus the one-low-derivative loss cannot be removed by the second scan or the nonlinear combination under the stated profile class. This does not contradict either the weighted stability or the scale-invariant energy estimate.

Replay check_two_plateau_noise_propagation.py verifies the algebraic cancellation of the inverse-mixing loss in the second error, exact Fourier shift identity, and a finite normalized synthetic stable perturbation against the bound. It is not a calculation of numerical graph conditioning.

## Full sup stability on a known finite log window

If the two profiles are known outside a common finite log interval I=[t0,t1], one can obtain full unweighted sup stability on I (without smoothness) from scans on I. Subtract their known outside continuations so that all reconstruction differences vanish outside I. Let d=−logρ>0 and choose N=floor((t1−t0)/d)+1. Every plateau step shifts left by at least d; hence its truncated averaging P_I, taking values zero below t0 for a difference, satisfies P_I^N=0. The exact inverse on I is c^(-1)Σ_{j=0}^{N−1} P_I^j, with norm ≤N/|c|. Known outside contributions to the raw equation are simply subtracted.

For the full theta perturbation use (M_0=3D_0W) as a uniform sup bound when the other profile is bounded in [0,1]. It follows either by taking the p=0 absolute kernel count directly, or by bounding the two singleton terms with ||g(A)−g(As)||≤2||g||∞ and the passive kernel mass bound D0. The perturbation can access w>A, so **known continuation above t1**, not just below t0, is essential here for controlling unknown differences by their I norm. With β_j=|c_j|/N and εM0<β_v, the same two scan error inequalities above hold in full sup on I, with admissible clipping on the first slot and a Neumann inverse on differences supported in I. The constants depend on the log width t1−t0 but not on the absolute location of I, hence are invariant under moving the whole observation window by a common scale. They cannot be uniform as the log window grows, in agreement with the smooth slow-packet counterexample.