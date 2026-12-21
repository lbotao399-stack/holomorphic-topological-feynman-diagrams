# Compact cusp-profile inverse: optimal logarithmic coarse stability

This is an inverse statement for the **cusp coefficient curve**, not for the full boundary amplitude. Use the rational radial CDF A from MIXED_EAR_DN_CUSP_RATIONAL_LAW_AND_COMPACT_CURVATURE.md. A compact nonincreasing positive-radius derivative profile H is described by its probability cut measure ρ, H(t)=ρ((t,∞)); one may take smooth profiles or their monotone limits. If a bound S>0 for the cut support is known, set t=s/S∈[0,1] and z=(B/x)S. In normalized coordinates the measured curve is
  F_ρ(z)=40 c_H(B/x)=∫₀¹ A(zt) ρ(dt).
We use a fixed positive narrow interval 0≤z≤h=2^-12. The metric is precisely W₁ between the normalized cut measures, equivalently the L¹ distance between the two normalized survival profiles. Undoing the support scale multiplies the profile L¹ bound by S.

**Theorem.** Under deterministic absolute measurement error δ, the optimal worst-case coarse error is of order 1/log(1/δ) as δ↓0. The upper bound uses only O(log(1/δ)) explicitly located samples and needs no smoothness of the cut measure. The lower bound holds for access to the whole narrow curve, even if both profiles are smooth and constant near zero and infinity; no common derivative-norm bound is imposed. The absent 11th Taylor coefficient impairs neither exact injectivity nor this order of stability. There is no uniform Hölder stability under these assumptions.

## Moment extraction from finitely many narrow-scale probes

The Taylor expansion of A(r) on |r|<1 has a₀=0, a₁=65/126, and
  a_k = (−1)^k (k−11)(k²−25k+102)/3024,   k≥2.
Thus |a_k|≥1/3024 for k≥1 except 11, while |a_k|≤(k+1)³ for all k. If m_k=∫t^k ρ(dt) then the data coefficients are a_k m_k. The missing m₁₁ will not be extracted separately.

Take dyadic N≥32, M=2N, and M+1 scaled Chebyshev grid points
  z_j = h[1+cos((j+1/2)π/(M+1))]/2,  j=0,…,M.
For two probability candidates whose node values differ by at most δ_0, form the polynomial of degree M that interpolates their difference in u=z/h. The Taylor tail truncated at M is bounded on u∈[0,1] by 2(M+2)³ h^(M+1) since |m_k−m'_k|≤1 and successive terms have ratio at most 8h. The interpolation operator's coefficient ℓ¹ norm on node values bounded by ε is at most 3·7^M ε. Indeed the shifted Chebyshev coefficients are at most 2ε by discrete cosine orthogonality; the ordinary monomial coefficient norm of T_j(2u−1) is at most 7^j by the three-term recurrence (multiply by 2(2u−1), whose coefficient norm is six). Summing the geometric series gives the stated bound. Apply it both to the node errors and the Taylor tail. Since the Taylor part is already degree M, for every k≤N except 11 (with m₀=1 known) we obtain
  |m_k−m'_k| ≤ 3024·3·7^(2N) h^(−N) [δ_0+2(2N+2)³ h^(2N+1)].
This is an explicit exponentially ill-conditioned moment extraction, with no analytic continuation to other branches. For true measurements accurate to δ, any two compatible candidates have δ_0≤2δ. A reconstruction can simply choose a probability measure minimizing the maximum residual on the specified nodes: compactness in the weak topology ensures existence, and the true measure provides the error certificate. A finite atomic realization exists if desired by applying Carathéodory to the finite vector of node values.

## Losing the 11th coefficient costs no coarse approximation order

For a real 1-Lipschitz test f on [0,1] with f(0)=0, there are degree N polynomials P_N with ||f−P_N||∞≤C/N and bounded ||P_N||∞. For completeness this follows by applying the elementary Jackson trigonometric kernel [sin(mθ/2)/sin(θ/2)]⁴ to f((1+cosθ)/2): its normalized first absolute moment is O(1/m), since its normalization is bounded below by c m³ on |θ|≤1/m and its first moment is bounded above by C m² using the minimum of m⁴ and (π/|θ|)^4. The resulting even trigonometric polynomial has degree at most 2(m−1), so it is a polynomial in cosθ. Choose m comparable to N.

Choose these P_N over dyadic N. Telescoping successive approximants, their degree-N difference has size O(1/N) in sup norm. The classical Markov bound on [0,1], applied 11 times, is ||p^(11)||∞≤(2N²)^11||p||∞ for degree at most N. Thus summing the geometric telescoping derivative bounds gives
  |[t^11]P_N| ≤ C₁ N^21,
not the cruder O(N^22) from bounding one approximant directly. On the other hand the coefficient b_N=[t^11]T_N(1−2t) has magnitude at least c₁ N^22. Indeed the Chebyshev differential equation at 1 gives
  T_N^(11)(1)= [∏_(j=0)^10(N²−j²)]/(21!!),
and the shift contributes 2^11/11!. For N≥32 each factor has an absolute fixed positive comparison to N². Therefore replacing P_N by
  Q_N(t)=P_N(t)−([t^11]P_N / b_N) T_N(1−2t)
removes exactly the unavailable monomial and changes the uniform approximation by at most C₂/N. Its coefficient ℓ¹ norm is still at most C₃ 7^N by the earlier Chebyshev bound with its bounded sup norm. No artificial recovery of m₁₁ or division by a zero Taylor coefficient is used.

## Finite-data upper bound and exact injectivity

Apply Kantorovich's real-line dual formula for W₁ to f, using Q_N to test ρ−ρ′. The uniform polynomial approximation yields O(1/N). Apply the finite moment bounds to its remaining coefficients:
  W₁(ρ,ρ′) ≤ C [1/N + (343/h)^N δ_0 + (N+1)^3 (343h)^N].
All constants are absolute for the chosen normalized h; their size is irrelevant to the order statement. Since h=2^-12, 343/h<2^21 and 343h<1/8. Choose the largest dyadic N≤(log₂(1/δ))/42 for small δ (enlarge C for the trivial small N regime). Then W₁≤C′/[1+log(1/δ)] using at most O(log(1/δ)) samples. This controls every coarse integral of the survival profile by its L¹ error; it is not uniform pointwise control at profile jumps.

Exact injectivity is simpler: analytic exact data on any narrow interval recover all m_k for k≥12. These are the full moments of the finite compact measure t^12ρ(dt), uniquely determining it by polynomial density. This determines ρ for t>0; any atom at zero is determined by the total probability (and is physically irrelevant if one records only H on the open half-axis). Thus the missing one monomial creates no invisible compact profile.

## Matching lower bound, including smooth compact profiles

For each n≥1 take knots t_j=1/4+j/(2n), j=0,…,n, and define the two probabilities from the positive and negative halves of
  ρ_+−ρ_- = 2^(1−n) Σ_(j=0)^n (−1)^j binomial(n,j) δ_(t_j).
Their moments below degree n agree exactly (nth finite difference). The forward curves consequently satisfy uniform discrepancy ≤2(n+1)^3 h^n over **all** 0≤z≤h. The cumulative signed mass up to knot k is 2^(1−n)(−1)^k binomial(n−1,k); summing its absolute values over equal gap lengths 1/(2n) gives W₁=1/(2n) exactly. If smooth profiles are required, convolve both cut measures with the same smooth compact probability supported in [−1/(100n),1/(100n)]. Equal low moments persist by the binomial theorem, support remains inside (0,1), and moving each law this small distance leaves W₁>1/(3n). Their corresponding derivative profiles are smooth, nonincreasing and flat near zero.

Choose n proportional to log(1/δ) large enough that the entire forward discrepancy is ≤2δ. The midpoint of the two forward curves is then an identical admissible noisy data set for either profile, forcing at least half their W₁ distance for any reconstruction based on that data. Hence worst-case error is bounded below by c/log(1/δ), matching the upper order. This lower bound is for any reconstruction, even continuum or adaptive measurements in the narrow window under deterministic errors. It does not apply if additional uniform smoothness or finite-dimensional parametric resolution is assumed. The noisy inverse is logarithmic because high accessible moments are exponentially suppressed, **not** because of the isolated missing 11th moment.
