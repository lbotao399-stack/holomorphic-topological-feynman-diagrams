# Fixed-source derivatives as normalized original-width face insertions

Use the exact fixed-source strict signed even-path full-width graph. Let
Q(ξ,y)=E P(ξ+yΣq_i), y=1/g₀, be its normalized definite polynomial after all other original widths, with the same normalization at fixed y; q_i=g_i/(g_i+t_i), independent cube coordinates. The identities below refer to the actual signed polynomial, not a comparison of absolute integrands.

For k≤m select k distinct original path fractions. By the fundamental theorem of calculus once in each selected variable, at a single fixed physical source,
  ∂_ξ^k Q(ξ,y) = y^(−k) Σ_(j=0)^k (−1)^(k−j) binom(k,j)
                     E P(ξ+y(j+V_(m−k))).
Here V_(m−k) is the sum of the unselected uniform fractions. The coefficient follows because ∂_{q₁}…∂_{q_k}P=y^k∂_ξ^kP, and symmetry makes all faces of the same count j identical. All integrations are absolutely convergent by the inherited positive-width reduction.

Each face value is a normalized one-sided limit of genuinely positive original domains, not a prescription to set a Schwinger width to zero in the unreduced integrand. For face ε∈{0,1}^k, take q_i≤δ for ε_i=0 and q_i≥1−δ for ε_i=1. These are original aspect-ratio inequalities. The domain amplitude divided by δ^k is exactly
  B_ε(δ)=E P(ξ+y(|ε|+V_(m−k)+δ Σ_i(1−2ε_i)U_i)),
with U_i independent uniforms and independent of V. This follows by affine substitution in the flat cube factor. Consequently B_ε is an exact polynomial in δ, and B_ε(0) is the required face value without dropping any old signs or changing the fixed source.

More explicitly, for any δ_*≤1 let C₂ bound |P''| on the compact source support [ξ,ξ+my]. Taylor's integral remainder gives
  |2 B_ε(δ/2)−B_ε(δ)−B_ε(0)|
     ≤ (3/4) y² δ² k² C₂,  0<δ≤δ_*.
Both arguments of P stay on that interval; the linear term cancels exactly, and |Σ_i(1−2ε_i)U_i|≤k bounds the two remainder terms. The formula gives a deterministic boundary extrapolation error when supplied directed bounds for the two normalized bin integrals and a certified C₂. It is not a claim about variance or optimal estimates and does not require fitting any endpoint coefficients. Exact interpolation in δ is also possible since the finite polynomial cap persists, but is not needed for this error bound.
