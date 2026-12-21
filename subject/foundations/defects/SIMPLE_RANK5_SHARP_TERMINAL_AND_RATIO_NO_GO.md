# A sharp exterior-terminal probe and an all-width no-go for the old terminal

Use the named simple rank-five graph and sources from SIMPLE_RANK5_NAMED_LABEL_NARROW_TERMINAL.md: core (D,D,N,D,D,N), source ear (N,N), exterior (ru,u0,r0)=(N,N,D), same unit quotient source and global source data. All statements concern the actual normalized inward lower chain after joint Schwinger cutoff removal. There are two different physical placements of an unknown real even bounded continuous profile h. Moving it is essential to the contrast.

## No-go with h left at nonshared old terminal 1

With h at the nonshared old terminal 1, the old conditional response can be written
$$
 O_h(x)=\int h(xv)d\mu(v), \qquad x>0,
$$
where μ is the finite signed weighted projective law of \(v=|X_1/X_0|\) (including physical signs, sourced-ear factors and the articulation half-space sign). Its log pushforward has an L¹ density m(t): at any fixed projective ratios and gamma auxiliary parameter, the two real coordinate rows are independent, and reducing to their two-dimensional density then pushing by their quotient uses an ordinary Jacobian off the null coordinate axes. Integration of other variables preserves absolute continuity and the bound from the original absolute chart measure. There is no evaluation term or atom at any v.

In particular choose a fixed smooth compact log window φ and physical profile pair
$$
 h_n^\pm(x)=\tfrac12\pm\epsilon\,\phi(\log|x|)\cos(n\log|x|),
 \qquad h_n^\pm(0)=\tfrac12,
$$
with ε small enough that both are between zero and one. Their difference is separated both in logarithmic L² and in sup norm (and remains separated modulo constants). Yet the old response perturbation tends to zero **uniformly over all positive x**. Indeed for either complex sign exponential mode, Fourier inversion yields a sup bound by
$$
 (2\pi)^{-1}\int|\widehat m(\pm n+\xi)|\,|\widehat\phi(\xi)|d\xi\longrightarrow0
$$
by Riemann–Lebesgue and domination, and the cosine is the mean of the two modes. This is stronger than an L² counterexample on any fixed range of anchors. For the actual exterior assembly,
$$
 |\Delta K_h(A,\delta)|\le
 \frac{\delta}{A}\|f_0\|_\infty\|g\|_\infty
 \sup_{x>0}|\Delta O_h(x)|.
$$
Thus **all** A>0, 0<δ<A, bounded shared and exterior profiles with fixed sup bounds, even their exact Volterra deconvolution to O_h, fail uniformly on this high-frequency sequence. This does not merely select an unhelpful width sequence.

The same argument is uniform for any L¹-compact family of log ratio kernels, including finite families of parity-compatible signed labels or Gaussian and tent diagnostic widths on the other old variables. For the latter, before the pushforward their scalar weights have the form b_j(θ_j V_j), where each ratio V_j is nonzero almost everywhere in the real charts and each fixed bounded continuous shape b_j has finite limits at zero and infinity. The compactified parameters 0≤θ_j≤∞ give an L¹-continuous map of bounded weights against the fixed absolute measure, by dominated convergence. Log pushforward contracts total variation, and each resulting kernel has a density. Hence the image is L¹-compact; a finite-net proof gives uniform Riemann–Lebesgue. This covers even arbitrarily small or large members of these Gaussian/tent width families in their **unnormalized physical response**. It does not cover unbounded renormalization of a vanishing-width sequence, changing the graph to put h on a different vertex, or unrelated externally oscillatory test multipliers.

## A genuinely sharp single-label exterior-terminal placement

Now insert the *same unknown profile h* at exterior broad vertex u, and at old terminal 1 use a **known** Gaussian of width L_A=ℓA, for a small fixed dimensionless ℓ. Leave profiles one at other nonshared old sites. Choose an even shared marker (f_0(x)=F(|x|/A)), where F≥0 is a nonzero smooth compact bump supported in ((\eta,\rho)\), (0<\eta<\rho<1). In particular f0=0 at zero, allowed here: the full old collision then vanishes directly by f0(0), and every other prefix exclusion remains valid (supported displacements, radial wedge, and the exterior pair cancellation). No sign-changing marker or label average is used.

The proved named narrow coarea gives (R O(R)\to C>0) in its common orientation for the known Gaussian. Choose ℓ so small that O(s/ℓ)>0 for all s in the support of F. This choice exists for every fixed η>0 and is independent of the variable anchor A. The exact physical response has the ordinary exterior singleton form
$$
 K_h(A)=\frac{\epsilon}{2}\int_\eta^\rho
       F(s)O(s/\ell)[h(A)-h(As)]ds .
$$
Indeed on r u singleton the broad profile becomes h(A), and on u0 singleton it becomes h(x0). The original opposite-image pair normalization is dx/(4A) in each case, with common reflected exterior D sign and opposite low face orientations. Their equal even x0 halves give the factor displayed; same-image wedge is exactly zero, not a cancellation assumption. Thus the unknown h now has an actual nonzero **evaluation atom at A**, as opposed to the absolutely continuous ratio pushforward at old1.

Set (C_\ell=\int F(s)O(s/\ell)ds>0) and probability weight (w_\ell=F O/C_\ell). One physical calibration obtains C_ℓ including orientation: use a known continuous even profile h_cal scaled by A, identically zero for |x|≤ρA and identically one for |x|≥A. Then \(K_{h_\mathrm{cal}}=\epsilon C_\ell/2\) exactly. Its magnitude is strictly positive; if ℓ is chosen in the established positive asymptotic range, it is at least \,\((C\ell/4)\int F(s)/s\,ds\). This raw throughput can be small with ℓ and is not claimed noise-free merely because the normalized conditioning is good.

The calibrated log multiplier for this probe is (1-\int w_\ell(s)s^{i\xi}ds). It has no zeros off ξ=0 because the positive probability density is nonzero on an interval and a nonzero Fourier phase cannot be constant there; the origin zero is simple with derivative \(-i\int w_\ell(s)\log s\,ds\). The high-frequency limit is one. In fact O(R) is smooth for R>0 by differentiating its bounded Gaussian marker against the finite signed graph measure, so our smooth compact bump makes the smoothing part decay faster than every fixed inverse Fourier power. The inverse on any frequency band |ξ|≥e0>0 is bounded and tends to identity at high frequency. As with other probability difference probes, the additive constant remains invisible, and a causal telescoping inverse exists modulo h(0) since s≤ρ<1.

This is an admissible second terminal measurement provided the desired profile can be placed at exterior u. The preceding all-width no-go applies if physical constraints require h to remain at nonshared old terminal 1. These are different observation classes, not a workaround within the original ratio measure.

The replay check_rank5_sharp_terminal_and_uniform_no_go.py checks exact exterior determinant cancellation and signs again from differential matrices, plus a smooth compact example exhibiting the uniform high-frequency contrast between an L¹ kernel and an atom-minus-L¹ kernel. The general analytic proof, not sampled numerics, supplies the bounds.
