# One actual simple downward root on [.9,1] for the fixed reflected Gaussian source

For the original physical compensated DN Gaussian \(H=e^{-p^2}\) at fixed signed \(a=-1\), normalized \(\mathcal A=(96\sqrt\pi/5)xF_H\), the exact integrated observation derivative obeys
\[
\mathcal A'(w)<-.65\qquad(.9\le w\le.992)
\]
by the whole-width directed replay below. Together with the separate analytic actual derivative \(\mathcal A'(w)<-.03\) on \([.992,1)\) and checked opposite signs \(\mathcal A(.94)>.003,\ \mathcal A(.988)<-.0115\), this gives **exactly one root on [.9,1], a simple downward crossing in (.94,.988)**. This is not a general source statement or a root count below w=.9 or to the right of equality. It is distinct from the positive renormalized finite part J. Scope: direct fixed-width derivative enclosure, not an inference from that finite part.

## Actual derivative enclosed throughout a width box

At fixed native b,L use \(s=1-w,\ \alpha=s^2/w,\ v=b/w,\ K_D=v^4/(v+L)^5,\ K_P=v^4/(v+L)^4\), \(D_s=D_w(L)/\sqrt L,\ P_s=P_w(L)/\sqrt L\) with the physical sign of the primitive. Put \(U=\int e^{-s²L}(K_DD_s-K_PP_s)dL\). In the full response use the exact fixed-b derivative
\[
f'_w(b)=w^{-1}e^{-\alpha b}B_w(b)
\left[\dot U+ \Big(\frac{\partial_w B_w}{B_w}-w^{-1}-\alpha'b\Big)U\right].
\]
The actual correlated B is strictly positive and \(0\le \partial_w B/B\le1/(2w)\) by the positive deficit covariance identity. The scalar \(\alpha'=1-w^{-2}\) is not discarded, and this processing does not assume \(\dot U\) or the high-b tail has a sign.

For the exact angular derivative write \(Q=L/(L+d)\), \(\mu_+=1-\theta+w\theta,\ \mu_-=1-\theta-w\theta\), \(G_\pm=e^{-Q\mu_\pm^2}\), \(h_\pm^\circ=\mu_\pm\int_0^1 e^{-Q\mu_\pm^2 u^2}du\), and \(E=e^{-4wL}\). After the common angular factor \(d\theta/\sqrt{L+d}\), the four angular terms are
\[
\begin{split}
D &: \tfrac12 F^4(G_++EG_-),\\
D_w' &: \tfrac12 F^4[-2Q\mu_+\theta G_++E(2Q\mu_-\theta-4L)G_-],\\
P &: -F^3[(1-w)h_+^\circ+(1+w)E h_-^\circ],\\
P_w' &: -F^3[-h_+^\circ+(1-w)\theta G_+
+E\{h_-^\circ+(1+w)(-\theta G_- -4L h_-^\circ)\}].
\end{split}
\]
The coefficients \(F=1/2+\theta\) are the actual a=−1 source. The replay differentiates the common L attenuation with \(+2sL\), and uses exact relative kernel derivatives \((-4+5v/(v+L))/w\) and \((-4+4v/(v+L))/w\) for D and P. Thus angular differentiation, both true phases, the radial derivative and changing v are all included. The angular map \(\theta=u^2/(1+u^2)\), plus its reflection, removes the endpoint measure factor as in the accepted direct value replay; the stable square-root factor is \(r/\sqrt{L+r^2}\), \(r=u/(1+u²)\).

## Directed integration and endcaps

Run the adjacent standalone MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_ACTUAL_UNIQUE_ROOT_REPLAY.js (single Node process, e.g. nice -n 19). It uses eleven whole observation bands with endpoints .9,.91,.92,.93,.94,.95,.96,.97,.98,.988,.990,.992. It does **not** check samples of w within a band. Every angular/radial interval has the full w and b intervals. For the L-cell P positive kernel mass use its exact primitive \(v[(1+L_0/v)^{-3}-(1+L_1/v)^{-3}]/3\) monotone in v. For D mass keep \(K_D=v^{-1}(1+L/v)^{-5}\): at v∈[v0,v1] its cell mass lies between (v0/v1) times its exact mass at v0 and (v1/v0) times its exact mass at v1. Those exact endpoint expressions themselves are enclosed by guarded reciprocal-power arithmetic before subtraction, including near coalescing endpoint powers. Relative padding in arithmetic is \(2\cdot10^{-11}(1+\max|{\rm endpoint}|)\), and exponential bounds use an explicit \(10^{-11}\) absolute allowance (range reduce by 64, 20 alternating terms, six squarings; the ξ∈[0,.75] next term and binary64 errors are below this). The h primitive is its alternating Taylor with 40 terms and the same outward interval padding; its argument remains near [0,1]. All scalar square roots use the existing bracket/squared-endpoint check. Logs used to choose bin nodes need not be exact: the generated increasing binary64 partition nodes themselves define the enclosure, with exact chosen binary powers as cutoffs and guarded interval expressions thereafter.

For b≤12 use the exact phase-weighted covariance polynomials through mode 18, actual positive pin BetaPrime bins, exact BigInt bin masses and the geometric Poisson remainder, as in the previous value audits. Use monotonicity in w to take the shape lower at the left width and upper at the right width in each b cell. For b≥12 use directed powers and analytic b-masses of the active/mixed rate cumulants: upper \(.452 b^{-3/2}+.28 b^{-2}+.585 b^{-5/2}+.107 b^{-7/2}\), lower max with zero of the active lower minus either original \(.56 b^{-2}+1.17 b^{-5/2}\) mixed cap or the refined \(b^{-9/4}+1.2b^{-5/2}\) bound. These are valid for actual pin-weighted mixture (phase and pin not made independent). Use the full b-cell signed multiplication with the true positive mass and the attenuation interval. All real rate caps / shape derivative prerequisites are in MIXED_EAR_DN_GAUSSIAN_BOUNDED_OBSERVATION_DERIVATIVE_REDUCTION.md, MIXED_EAR_DN_GAUSSIAN_J_SMALL_B_AND_SHAPE_DERIVATIVE.md, and MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_LEFT_MONOTONE_SIX_THOUSANDTHS.md.

Endcaps:
- For \(0<b<\varepsilon=1/256\), use \(B≤4.125\sqrt b\), \(|U|≤3.1\), \(|\dot U|≤17.29+.104b+1.5\sqrt b\), \(0≤B'/B≤5/9\), and \(|\alpha'|<.24\). These actual signed angular bounds follow from MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_IMPROVED_LEFT_ENDPOINT_COLLAR.md and its weighted addendum; their underlying positive minus reflection and conservative absolute derivative bounds apply throughout [.9,1), not just the collar where originally integrated. The product formula bounds the entire missing magnitude by \(104(2/3)\varepsilon^{3/2}<.018\). Use +.018 in every directed upper.
- Set both large cutoffs to the first power of two ≥64/(1−w_max)². The numerical guard verifies ≤1048576 and \(s_{\min}² L_{\max}>63.99\), with a width rounding allowance. For L≥Lmax, \(K_D≤256,\ |K_D'|≤5K_D,\ K_P≤1,\ |K_P'|≤5\) on b≥ε. Gaussian/primitive integrands and derivatives with actual radial Gaussian, phase and coefficient derivatives are bounded in magnitude by \(10^5(1+L)e^{-s_{\min}²L}\) (before b integration). E.g. use \(D_s≤6/\sqrt L,\ P_s≤12/\sqrt L,\ |\partial_wD_s|≤(12+12L)/\sqrt L,\ |\partial_wP_s|≤(17+32L)/\sqrt L\), and \(2sL≤.2L\). Since s_min≥.008 the integral of this envelope beyond Lmax is <10^−12, far inside the explicit per-ear interval 10^−6 tail allowance. Local analytic kernel mass evaluations have outward interval operations; the floor/ceiling error is not placed in an unattested global correction.
- For b≥Bmax equal to that large cutoff, \(B≤1.5 b^{-3/2}\) and the same global ear bounds imply \(|f'_w|\le 2b^{-1/2}e^{-s_{\min}² b}\) there (its linear factor before multiplication by B is ≤b). Its analytic integral above cutoff is <10^−20. The additional final +10^−5 covers this tail and the binary64 accumulation guard. The small-b and L errors are separate, not silently absorbed into point estimates.

Frozen relative-padding replay verifies every width-band upper <−.65. The computed upper on [.90,.91] is the least negative (about −.70794); [.94,.95], [.95,.96], [.96,.97], [.97,.98], [.98,.988] are respectively about −.93923, −1.00384, −1.05047, −.99750, −1.00621. Last [.988,.990],[.990,.992] are about −2.18981,−2.27229. These outward estimates incorporate positive tail contributions (several bands' b>200 contribution is positive), so the conclusion is not a claimed pointwise sign or a favorable-terms-only integration.

For the final uniqueness implication rely only on the already directed true signs in MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_DIRECT_NARROW_ROOT_BRACKET.md, actual continuity at 1, and the analytic negative slope on [.992,1) from MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_LEFT_MONOTONE_EIGHT_THOUSANDTHS.md. The endpoint replays are not nested in this derivative run; the genuine root is simple because the enclosing finite-width derivative is bounded strictly away from zero. No value signs in other source families and no global assertion for w below .9 are obtained.

## Standalone replay order

Run `node observation094.js`, `node observation0988.js`, `node derivative_replay.js`, and `node collar_constants.js` from this directory. The [directed endpoint proof](DIRECT_OPPOSITE_SIGNS.md) explains the first two. The [analytic collar proof](ANALYTIC_COLLAR.md) covers .992≤w<1. The full derivative replay encloses width bands, not interpolated width sample points. The directed endpoints and all eleven derivative bands were independently rerun after freezing the source.