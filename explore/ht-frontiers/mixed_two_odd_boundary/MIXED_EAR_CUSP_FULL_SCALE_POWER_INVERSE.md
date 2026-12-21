# Full-scale cusp inverse: degree-two kink, optimal annular power stability

This concerns reconstruction from the **cusp coefficient curve** based on the exact rational radial CDF A in MIXED_EAR_DN_CUSP_RATIONAL_LAW_AND_COMPACT_CURVATURE.md. It does not assert an inverse for the full physical amplitude. Normalize a known maximal cut scale to one, so a derivative survival profile H_cut is represented by a probability ρ on [0,1], and the data are F_ρ(z)=40 c_H=∫A(zt)ρ(dt). Absolute coarse derivative error is W₁ between the cut measures, equivalently L¹ distance of their survival profiles. The normalization of a physical support [0,S] multiplies the resulting error by S.

**Annular theorem.** For known support in [a,1] with a>0 and genuine interval length, the sharp worst deterministic modulus from full-scale data is Θ(δ^(1/3)) in W₁. For the upper bound it suffices to measure on a finite log interval enclosing all scale/threshold crossings and extending a fixed margin on both sides. Only O(δ^(−1/3)) explicitly spaced measurements are needed. The lower holds for continuum data at every positive scale, even for smooth profiles flat near the physical zero. In contrast, the narrow interval confined below all crossings has the previously proved logarithmic modulus. Constants may depend on the known annulus; neither a uniform constant as a→0 nor any pointwise survival recovery is asserted.

**Full support extension.** For arbitrary compact cut support [0,1], including accumulation or probability at zero, full-scale data yield W₁≤C_p δ^p for every p<1/3; the same δ^(1/3) worst-case lower still applies by the annular subclass. This establishes the sharp limiting exponent but does not assert the endpoint upper without the annular assumption.

## Exact mechanism in logarithmic coordinates

Set u=log z, y=−log t, and K(u)=A(e^u). For two cuts use the difference of their probability laws on y, and denote its cumulative by G(y). Then
  F(u):=F_ρ1(e^u)−F_ρ2(e^u) = (K′*G)(u).
This is integration by parts, since K(−∞)=0 and G vanishes on the lower side. If t=0 has mass, its contribution to F is zero and the finite-y cumulative may tend to a constant at +∞; the same boundary argument applies. We have |G|≤1 and TV(G)≤2. The physical W₁ equals ∫₀∞e^(−y)|G(y)|dy; on annular log support I=[0,L], L=−log a, this is comparable (factor a to one) to ||G||₁. The metric identity follows from the real-line cumulative formula for W₁, noting that a log cumulative is the original cut survival at t=e^(−y).

The rational CDF A is C¹ with a nonzero jump of A″ at r=1. Precisely, its left tail Q(r) has second derivative 4 ℒ″(2r+1), while its right tail adds 4 ℒ″(2r−1), and ℒ″(1)=1/12. Thus A″ jumps by −1/3. At u=0 the same jump occurs in K″ because K″=e^u A′+e^(2u) A″. Consequently, as distributions,
  K‴ = J δ_0 + R,       J=−1/3,
with R the ordinary third derivative on the open halves. The exact rational formulas imply that K′ and K″ are bounded and integrable, R∈L¹, and all regular derivatives used here have O(e^(−|u|)) tails. Also K′ is separately real analytic on the open halves and ∫K′=1. Hence
  F″=J G+R*G.
This **identity term in the second data derivative** is what is absent when the observations never straddle the threshold. Its sign is immaterial for the norm bounds, but its exact nonzero coefficient is essential.

## Finite-window Fredholm estimate and attainable sample design

Fix a compact log source interval I and a compact observation interval J0 with a nonempty margin beyond each edge of I. There is a constant C_{I,J0} with
  ||G||_{L¹(I)} ≤ C_{I,J0} ||J G+R*G||_{L¹(J0)}
for every G supported on I. Here functions are extended by zero. To prove it, convolution with R from L¹(I) into L¹(J0) is compact: y↦R(·−y) is continuous in L¹ and uniformly so on I, so its parameter integral is norm-approximable by finite-rank sums over a partition. If the estimate failed, a normalized sequence would have operator output tending to zero; the compact convolution and the nonzero identity term restricted to I force convergence to a nonzero G in its restricted kernel. For that G, F″=0 on J0. The function K′*G is real analytic separately strictly to the left and right of I, by the explicit rational branch and positive distance from singularities on compact subsets. Therefore F″ vanishes globally by continuation from the two margins. Then F is affine and integrable, hence identically zero. Fourier transform gives \hat K′\hat G=0. As \hat K′(0)=1 it is nonzero on a neighborhood of zero; compact support makes \hat G entire, so G=0, contradiction. This proof uses only qualitative analytic continuation for a fixed stability constant, not quantitative continuation of noisy data.

For a sample design, enlarge the known I by one unit on both sides, and fix J0 with another one-unit margin. Use a uniform mesh of spacing η comparable to δ^(1/3) on J0, with one extra node per side. Let Λ_η(v)=(η−|v|)_+/η² be the triangular mollifier. Then
  G_η=Λ_η*G,   ||G−G_η||₁≤2η,
  F_η″(u)=[F(u+η)−2F(u)+F(u−η)]/η².
For two candidate curves fitting samples to error δ, the latter is bounded by 8δ/η² at each cell center. Moreover TV(F_η″)≤(|J|+||R||₁)TV(G), uniformly, by the distributional identity and variation contraction. On each cell, its integral of absolute value is bounded by the center value times length plus length times local variation. Thus
  ||F_η″||_{L¹(J0)}≤C(δ η^(-2)+η).
Apply the fixed Fredholm estimate to G_η on the enlarged support and then compare G to G_η. This proves the upper with O(1/η) log-grid nodes, not a continuum measurement assumption. Any candidate probability compatible with the noisy nodes gives a reconstruction with this coarse guarantee.

## Matching smooth lower, even with continuum data

Choose a nonzero smooth bump χ supported strictly inside the log support interval and a smooth baseline probability density bounded below on its support. For n growing define G_n(y)=c n^(-1)χ(y) sin(n y), with fixed small c. The smooth density perturbation G_n′ has zero integral and bounded amplitude, so opposite halves added to the baseline are two valid probabilities. Their W₁ distance is ≥c₁/n by integrating |sin| on an interval where χ is bounded below. This remains true in the original t coordinate by the known annulus factor. Both cut profiles are smooth and compact.

Their data difference is F_n=K′*G_n. Twice integrating by parts against the sine gives
  ||F_n||∞ ≤ C/n³.
In detail, the distributional y-second derivative of χ(y)K′(u−y) has uniformly bounded total variation, using K‴=Jδ_0+R, K″ and K′ bounded, and the fixed smooth bump. This bound is uniform over all real u, so observing additional scales does not avoid it. Taking n comparable to δ^(-1/3) with large enough constant gives an identical admissible noisy midpoint curve for the two laws. At least half their W₁ separation is then unavoidable. This proves the optimal power under deterministic data errors, not merely a bound for a particular local difference algorithm.

## Optional full support with arbitrarily small exponent loss

For arbitrary cut laws on [0,1] keep y≥0 and define G_γ(y)=e^(−γy)G(y) for 0<γ<1. The target W₁ is at most ||G_γ||₁, and TV(G_γ) is uniformly bounded, using |G|≤1 and TV(G)≤2. Set
  ν_γ=e^(−γ u)K‴ = Jδ_0+e^(−γ u)R(u)du.
Its Fourier multiplier is (γ+iξ)² M(γ+iξ), where
  M(s)=∫ e^(−s u) K′(u)du
is analytic in |Re s|<1 by the exponential tails and M(0)=1. Its zeros are discrete in this strip. Therefore arbitrarily small positive γ can be chosen whose vertical line contains no zero, by avoiding the countable set of real parts of zeros. For each such γ, ν_γ has a bounded convolution inverse in the unitized L¹ algebra by Wiener's lemma: its finite-frequency multiplier never vanishes and its value at the unitized augmentation is J≠0. One can obtain this version directly from the standard character criterion for commutative unital Banach algebras: a nonzero L¹ character acts on translations by a bounded continuous character of ℝ, hence is a real Fourier frequency, with augmentation the only remaining character. The derivative multiplier identity above follows by distributional integration by parts within the analytic strip.

If the complete full-scale traces differ by at most δ, they also obey |F(u)|≤C e^u because A(r)≤C r and t≤1. Thus |F(u)|≤min(δ,C e^u). For a smooth compact mollifier φ_η, this gives
  ||e^(−γ u)(F*φ_η)″||_{L¹(ℝ)}≤ C_γ η^(-2) δ^(1−γ).
Indeed convolution costs η^-2, and the integral of min(δ,C e^u) against e^(-γu) is evaluated by splitting at u=log(δ/C); fixed support shift by η≤1 costs only a constant. The quantity on the left is exactly ν_γ convolved with e^(-γ·)(G*φ_η). Applying the bounded inverse controls that smoothed weighted cumulative in L¹ by the right side. Its difference from G_γ is O_γ(η), either by weighted translations or by writing it as G_γ convolved with e^(-γ·)φ_η (which has mass 1+O_γ(η)). Choose η=δ^((1−γ)/3). Since γ can be taken arbitrarily small, each p<1/3 is available after absorbing the constant, but this argument does not justify taking γ→0 uniformly or claiming the endpoint without an annular prior. The power lower remains valid by restricting to an annular subclass, so the limiting exponent cannot be improved.

## Sample count on an annulus is also optimal in order

The above O(δ^(-1/3)) node count is not just incidental. With m exact real-valued probes, deterministic worst W₁ error is at least c/m, even for adaptive probes and smooth profiles on a fixed annulus. Choose 2m+2 disjoint equal-width bins inside its log interior and one scaled smooth nonnegative cumulative bump in each, of height proportional to the bin width and derivative bounded uniformly. The baseline density is positive there, so any coefficient vector in the unit cube gives a valid positive probability by adding its cumulative derivative. Run the adaptive protocol on the baseline; its queried nodes fix at most m linear constraints for perturbations. The kernel subspace of coefficient vectors has dimension at least m+2; a vertex of its intersection with the cube has at least that many saturated coordinates (otherwise a nonzero kernel direction satisfies the active face constraints and splits the vertex). In particular positive or negative copies of this perturbation produce exactly the baseline data at the selected nodes, hence follow the same adaptive trace. Each saturated bump contributes a constant times the square bin width to the L¹ cumulative norm, giving separation at least c/m in both log and original coordinates. Thus attaining the noise-limited order δ^(1/3) requires order δ^(-1/3) exact or noisy probes in this unrestricted class. This is distinct from the lower bound against continuum noisy data; it concerns deterministic scalar cusp probes and no additional derivative-norm prior.

**Endpoint update:** MIXED_EAR_CUSP_FULL_SCALE_ZERO_TOUCHING_ENDPOINT.md closes the arbitrary compact full-scale endpoint at Θ(δ^(1/3)) by rational Mellin coercivity and an unweighted integrable inverse. The tilted p<1/3 argument here is retained as an independent weaker method; the original annular finite-grid and lower result remain unchanged.
