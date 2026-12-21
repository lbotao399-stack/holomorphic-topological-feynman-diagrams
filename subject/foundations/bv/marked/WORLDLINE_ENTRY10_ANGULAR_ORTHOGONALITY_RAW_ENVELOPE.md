# Angular orthogonality tightens the physical two-order perturbation guard

Retain both small same-focus supports of the raw nonradial envelope theorem: origin R=33/250 and marker R=65/512. Write r for the larger local radius, λ for the ratio of smaller to larger, and n,m for their unit directions (with the reflected marker convention in the marker chart). Both physical order labels are included separately throughout. The complete signed graph has the corrected lower bound L=0.0026847160533471267774828. The previous exact raw bound for the multiplier r²λ² is B<5189/10^9, obtained by replacing the projection-to-normal factor by 1 in each order. We retain that normal factor here without changing any star bound or normalization.

For fixed r,λ, the remaining scalar raw majorants for both stars and the source are independent of the angular variables. The angular factor still present in either order is N_λ=|e_t·(n−λm)|/|n−λm| (the alternate label or the marker reflection can reverse the unmodded sign, which is immaterial in the absolute bound). Both small balls have the full product probability sphere measure dΩ(n)dΩ(m); the denominator vanishes only on the coincidence null set and N_λ≤1. These facts apply to the two separately controlled physical order integrands, not only to a signed aggregate.

## Relative-angle Legendre modulation: height 2688

Let P₂(x)=(3x²−1)/2. For any fixed nonzero n−λm, a common Haar rotation of n,m sends its direction uniformly over the sphere without changing n·m. Therefore the normal factor averages to 1/2 conditional on n·m and the two radii. Independently, n·m is uniform on [−1,1]. Orthogonality makes the mean of P₂ zero; splitting its positive and negative regions at ±1/√3 gives its absolute angular mean 2/(3√3). Thus the exact joint multiplier for the uniform-angle envelope is 1/(3√3) rather than 1, simultaneously in both complete ordered-radius contributions. It is bounded outward by 192451/10^6 (check 27(192451/10^6)²>1).

Hence the explicit reality-preserving physical perturbation on both balls, zero outside,

    χ(r,λ,n,m)=2688 r² λ² P₂(n·m),

preserves strict positivity of complete entry 10, with exact radial-and-angular certified lower margin 1008367287816943707/2500000000000000000000000>0. More generally the amplitude 2688 may be replaced by any real measurable radial-and-order coefficient bounded by 2688 in absolute value. This allows independently chosen envelopes on the two labels; no branch cancellation is used or claimed.

## A genuinely axis-anisotropic quadrupole: height 2000

Let χ=2000 r²λ² P₂(n·e_t), with n the larger-radius direction in each physical label. This polynomial detects the fixed real top axis and is invariant under transverse complex conjugation, including the reflected marker convention because P₂ is even. The same common-rotation argument gives ∫N_λ²=1/3. The marginal n is uniform, so Legendre orthogonality gives ∫P₂(n·e_t)²=1/5. Do not assume independence of the factors: Cauchy–Schwarz on the *product* sphere measure gives ∫N_λ |P₂(n·e_t)|≤1/√15<1291/5000. The complete signed entry stays strictly positive with exact lower margin 12791133367816943707/2500000000000000000000000. The same holds with independent real radial-and-order coefficients bounded by 2000 in absolute value.

An unweighted independent orthogonality argument on the signed integrand would be invalid because the actual stars and marker factors depend on the angles. The stated exact factors apply after pointwise angularly uniform majorization of all other factors and before summing the full two-order bound. Neither assertion proves zero change of a common mode, pointwise or residue-branch positivity, or robustness outside the two focal supports. The standalone exact arithmetic replay is worldline_entry10_angular_orthogonality_check.cjs; it checks the rational outward square-root comparisons and the positive margins using the same archived raw B.
