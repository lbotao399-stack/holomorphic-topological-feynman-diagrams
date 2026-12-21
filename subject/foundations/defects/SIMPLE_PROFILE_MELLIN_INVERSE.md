# Exact Mellin inverse, sharp support caps, and an actual finite-width spectral band

**Later exact result.** For this particular graph, [the full cutoff-removed finite-width response](SIMPLE_PROFILE_EXACT_FINITE_WIDTH.md) equals the localized kernel for every core width below the anchor height. The bounds below remain valid but are not the strongest result for this topology; the exact theorem does not apply at finite Schwinger cutoffs.

Use the named noncollapsed simple K4-plus-outer-triangle graph, fixed source and physical labels of [the simple broad-profile graph](SIMPLE_K4_TRIANGLE_BROAD_PROFILE.md). Write ε for its common orientation sign and normalize its localized response as L(A)=12 ε K_loc(A). For independent bounded continuous even broad profiles g this is exactly

    L(A)=∫_0∞ k(x) g(Ax) dx,
    k(x)=1_{x≥1}/x²−1/(1+x)².

Thus the fixed-scale null sector, all-scale inversion and finite-width error can be separated cleanly. Here x is the dimensionless surviving real site height; it is not a normal coordinate at the four collapsed sites.

## Fixed A: sharp signed support constraints

The sign of k is strictly negative on 0<x<1 and strictly positive on x>1, with absolute mass one half on each side. At fixed A, the kernel nullspace is exactly equality of the two weighted means defined by these two measures after multiplying each by two. This is an infinite-dimensional codimension-one linear condition, not a condition that the broad profile be constant. For example positive compact bumps on the two sides can be tuned to cancel exactly in the localized response. A monotone nonconstant even profile instead has strict sign by the equivalent shift formula, provided monotonicity is understood on x≥0. These are classifications of the exact localized functional, not automatic zeros at finite width.

For 0≤g≤1 supported in |v|≤L, let r=L/A. The exact sharp suprema of the signed normalized functional are

    sup(−L(A)) = min(r,1)/(1+min(r,1)),
    sup L(A) = 0                          for r≤1,
               1/2−1/[r(1+r)]             for r>1.

Indeed each extremum picks its corresponding sign part of k inside the allowed interval, and continuous even compact profiles approximate the appropriate indicators in weighted measure. Requiring g(0)=1 does not change the suprema: for the positive side one may enforce this in an arbitrarily short interval near zero. Thus a nonnegative nonzero continuous profile supported inside L≤A has strict negative response. For an explicit broad profile choose g=1 on |v|≤0.9A, ramp continuously to zero by A, and zero outside. Its physical localized magnitude is at least (9/19)/12=3/76, exceeding the optimal tent magnitude and close to the universal cap 1/24. The previous finite-width <10^-9 error at δ/A≤10^-72 preserves this gap. This is broad fixed-profile support control, not an additional limit at the free high site.

## All anchor scales identify the localized profile up to a constant

Put t=log A and h(t)=g(exp t). The log-density is

    K_log(z)=1_{z≥0}e^(-z)−e^z/(1+e^z)^2,
    L(exp t)=∫_{R} K_log(z) h(t+z) dz.

For the Fourier mode exp(iξt), Euler's beta integral yields the exact symbol

    m(ξ)=1/(1−iξ)−Γ(1+iξ)Γ(1−iξ)
         =1/(1−iξ)−π ξ/sinh(πξ).

The imaginary part is ξ/(1+ξ²), so the only real zero is ξ=0, and it is simple. At small ξ, m(ξ)=iξ+O(ξ²); at large |ξ|, m(ξ)=i/ξ+O(ξ^−2). Thus no all-scale cancellation at any nonconstant pure log frequency is hidden in the profile kernel. More generally, suppose two bounded continuous even profiles give identical localized data for every A>0. Their difference in log coordinates is a bounded tempered distribution. The kernel has exponentially decaying absolute moments of all orders; convolution against it sends Schwartz tests to Schwartz tests, and the tempered Fourier identity is multiplication by the smooth symbol m (use the sign convention specified by the Fourier mode above). Since m has no zero off the origin, test functions supported away from the origin can be divided by m, forcing the Fourier distribution to be supported at {0}. Such a distribution is a finite combination of delta derivatives; its inverse transform is a polynomial. Being bounded, it is a constant, and continuity gives equality up to that constant at zero as well. Conversely constants are invisible since the kernel has total mass zero. This is an exact all-scale null classification in the localized problem, not a statement that finite-width constant profiles vanish.

## Actual finite-width shape-scaled response and stable band inversion

Now fix a *ratio* ρ with 0<ρ≤10^-72. At each A choose the four core marker profiles by scaling fixed even templates to width δ(A)=ρ A; keep the one broad profile g itself fixed while probing A. In the joint-cutoff-removed full physical response, changing A rescales all real coordinates by A and Schwinger times by A², with the hol angles and source currents unchanged. Original real heat forms are dilation invariant under this combined change as well. Therefore the finite-width response has the exact scale covariance

    12 ε K_ρ(A;g) = ∫_[0,∞) g(Ax) dμ_ρ(x)

for a finite signed Borel measure independent of A. One may construct it directly by pushing forward the finite signed sum of exhausted chart integrable densities under x=|u|/A; the known absolute chart majorants give finite total variation. In general it may have an atom at x=0. This expression and the following norm comparison are after the joint Schwinger cutoff limit; no uniform epsilon rate is presumed.

The established width bound is uniform for every continuous even profile with sup norm at most one. Applying it at A=1 and using regularity (or the dual characterization of total variation on signed Radon measures) gives

    || μ_ρ − k(x)dx ||_TV ≤ 1.2·10^−8.

Continuity does not obstruct this conclusion: bounded continuous tests approximate the relevant measurable signs in L¹ of the variation measure. In particular any atom at zero is controlled by the same norm. At positive x define the actual symbol m_ρ(ξ)=∫_(0,∞) x^{iξ} dμ_ρ(x). Bounded continuous cutoffs of x^{iξ} that vanish near zero agree in the limit by dominated convergence (and two real tests suffice if desired). The total variation estimate gives the uniform exact comparison |m_ρ(ξ)−m(ξ)|≤1.2·10^−8.

For h vanishing at t→−∞, the atom at zero gives no response. If h is square integrable and its log Fourier transform is supported on 10^−6≤|ξ|≤10^6 (for instance smooth compact Fourier support in this band), the actual normalized linear response is convolution with the finite log pushforward measure and has symbol m_ρ. On this band

    |m_ρ(ξ)| ≥ |ξ|/(1+ξ²) − 1.2·10^−8 > 9.8·10^−7.

Hence the actual finite-width response is injective on that band and stable in L², with exact inverse by division by its calibrated symbol. Using the explicit localized multiplier instead gives relative L² reconstruction error <0.0121 there, by the same norm bound divided by the minimum localized multiplier. These are exact finite-width spectral stability bounds for the scale-shaped probe family, not exact equality of the finite and localized kernels. Keeping an **absolute** δ fixed while taking all scales A is not covered; only δ(A)/A=ρ leads to one translation-invariant log operator.

The [replay](check_simple_profile_mellin_inverse.py) verifies the endpoint arithmetic for the spectral band, support caps and broad fixed support example.
