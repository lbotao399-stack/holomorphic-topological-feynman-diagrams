# Improved integrated optimal-action Fourier tail

For the established exact physical-minus-real-lateral-average decomposition, on any compact SPD family (and with fixed source vectors), one has
`|Tail_{λ≥L}(ρ)| ≤ C ρ^(1/2) (1+L)^(5/2) exp(−2πL/ρ)`
for 0<ρ≤ρ₀ and L above a common positive reciprocal-length lower bound. This improves the previous prefactor ρ^(−3)(1+L)^6. The bound retains the exact action, is not a shell asymptotic, and uses no nonvanishing assumption. In particular it need not be sharp at any fixed shell.

Use the previous split contour with ξ=2πλ/ρ, δ=1/ξ, y split at |y|=1−2δ and depths 1−δ or 1−3δ, respectively. Take ξ≥8 and ρ₀ small enough that every shifted source coordinate has modulus at most 1/16 in the orthonormal frame, uniformly. Work with the convention in which the physical prefactor outside the paired inversion integrand is ρ². Put X=x−id, w=(X,y), and D_j^±=1+(X±ρ c_{j,x})²+(y±ρ c_{j,y})². The inversion difference of the two shifted propagator products has the exact identity
`
(1/ρ)[1/(D_a^+D_b^+)−1/(D_a^-D_b^-)]
 = −4 (w·c_a)/(D_a^+D_a^-D_b^+) −4(w·c_b)/(D_a^-D_b^+D_b^-).
`
Any averaging factor 1/2 is unchanged. Thus only THREE mass-one inverse factors occur in each term; never bound a product of four as independent. The m=1 massless and mass-two unshifted factors are unchanged. The numerator is a bounded quadratic in w on any fixed real-coordinate box.

On |y|≤1/2 and a fixed real x interval, the massless factors are bounded away from zero (d≥5/8), and the massive factors obey
`|D_j^±| ≥ c[δ+(y±ρ c_{j,y})²+|x±ρ c_{j,x}|]`.
Indeed the real part is (1−d²)+(x±ρ c_{j,x})²+(y±ρ c_{j,y})² and the absolute imaginary part is 2d|x±ρ c_{j,x}|. By extending the positive upper bound to R² after translating, the integral of its inverse cube is O(δ^(−3/2)); explicitly the model integral ∫R²(δ+y²+|x|)^(−3) dx dy = π/(2 δ^(3/2)). Hölder with exponents (3,3,3) gives O(δ^(−3/2)) for the product of any three inverse factors. It is independent of near-coincidence of source shifts and of reciprocal direction.

On |y|>1/2 on the same box all massive denominators are bounded uniformly, and the massless reciprocal is bounded by C / sqrt(x²+(|y|−d)²). This is uniformly locally integrable in two real variables under variation of d, even without using the contour gap. At large real coordinates the same rational decay as in the original proof applies. Consequently m=1 shifted L¹ norm is O(ξ^(3/2)), and the contour transform after exact massless subtraction is O(ξ^(3/2) exp(−ξ)): the complementary safe-side massless rays contribute O(exp(−ξ)), as previously proved, and satisfy the same envelope. No new rearrangement of the massless or Abel term occurs.

For m=2 the same estimate can use the single light inverse factor (δ+y²+|x|)^−1, locally integrable with a uniform integral even at δ=0 (integrate x first to get 1+|log y|). All other inverse factors are uniformly massive. It follows that the shifted m=2 transform is O(exp(−ξ)). As before m≥3 have a strict stronger exponential bound, directly summable in m. Thus the total per pair is bounded by Cρ² ξ^(3/2) exp(−ξ). Summing using the compact-uniform O(1+L+j) packing count for unit reciprocal annuli gives the asserted tail.

## Independent normalization checks

For the Fourier convention exp(−iξx) with no measure prefactor, the radial massive model gives exactly
`∫R² e^(−iξx) (x²+y²+1)^−ν dxdy = [2π/Γ(ν)] (ξ/2)^(ν−1) K_(ν−1)(ξ)`.
Schwinger parameter t gives the Gaussian integral π/t times exp(−ξ²/(4t)); hence for ν=3 the multiplier is π ξ²/4, and for ν=2 it is π ξ. For ν=1 the identity is understood as the oscillatory transform, or via the convergent contour-residue expression when ξ>0. At a simple light pole, the x integral gives π/√(1+y²) times the multiplier at x=−i√(1+y²), and the y saddle contributes √(2π/ξ). Thus per reciprocal vector the simple-pole constant is π√(2π) ξ^(−1/2) exp(−ξ) times the multiplier, equivalently 2π√(π/2); count both members of the reciprocal pair only once. These conventions are consistent with the m=2 diag(1,4) benchmark: multiplier −2/27, λ=1/2 and ξ=π/ρ give −8π/(27√2) ρ^(5/2) exp(−π/ρ) after the external ρ² and the ± pair. Neither the Hölder bound nor this normalization test claims universal integer-phase cancellation of the full cubic-pole coefficient.
