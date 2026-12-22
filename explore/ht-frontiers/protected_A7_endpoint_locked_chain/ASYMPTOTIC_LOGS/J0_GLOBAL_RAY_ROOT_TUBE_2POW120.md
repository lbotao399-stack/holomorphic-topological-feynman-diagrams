# Global exact transverse root theorem with half-width 2^-120

For every real q with |q−1|≤2^(-120), the actual fixed-source conditional slice along Z=qW has exactly one zero for W>0. It is simple/upward, and lies in (800,825). This strengthens the earlier conservative global tube 2^(-4605) and the earlier local-only tube 2^(-120). There is no claim for larger asymmetry or for the total angular integral J(0).

Use ε=1/W, δ=q−1, T=W y and S(W,qW)=sqrt(q) W^(-7/2) E(ε,q). The preceding exact deformed endpoint certificate verifies strict opposite actual signs at W=800 and 825 throughout this q interval. Its exact q-jet pipeline (fully signed, through quadratic δ degree, with 325 raw mixed interpolation values and four off-grid checks of all channels) is reconstructed here for the two complements, not just evaluated at q=1. Tail estimates from the fixed integer absolute norm majorants are retained as |δ|³ times those norm bounds. Neither the sign chart nor an angular pointwise sample is inferred to imply a signed integral without proof.

## Complete derivative range for W≥8

Use the same exact common derivative numerator
 N=2 R_ε ΨLQ−R(39 Ψ_ε LQ+30 ΨL_ε Q+24 ΨLQ_ε),
with R the positively integer-normalized signed numerator and all three factors cleared positively. Compute exact q jets through degree two, and retain the entire uncomputed cubic-and-higher tail by the certified absolute majorant. For each of the 77 y coefficients, the retained polynomials in ε are bounded by their exact rational midpoint expansion. Five closed slabs cover ε∈[0,1/8]: [j/40,(j+1)/40] for j=0,1,2,3 and [1/10,1/8]. All coefficient guards remain strictly positive after q-jet variation and tail losses throughout |δ|≤2^(-120), on all five slabs. This is an exact sign of the combined derivative numerator; multiplying by the negative physical constant gives E_ε<0 for the entire ray region W≥8. Derivative/integral exchange follows from the compact fixed Jacobi weight and positive denominator factors. The exact endpoint signs therefore force a unique simple upward zero on W≥8, and no other root in this range, including the large-W tail.

## Signed complement 0<W≤8 without new signed samples

Set η=W/(1+W), T=(1+W)y. The new angular projective profile is (1−η,y,η,qη). For each homogeneous polynomial of degree d (d=72 for R, and 2,1,2 for Ψ,L,Q), its already reconstructed q jet on (ε,y,1,q) is transferred exactly by
  f_small(η,y,δ) = η^d f_wide((1−η)/η, y/η, δ).
This identity is polynomial: each monomial y^i ε^j maps to y^i η^(d−i−j)(1−η)^j and all exponents are nonnegative. The corner η=0 is understood by this polynomial identity, not a singular evaluation. No new sampling or interpolation follows from changing charts. The signed R tail in each y coefficient is bounded by MS·|δ|³, using the separately authenticated l¹ majorant MS of the raw integer numerator on this small-width chart; the exact geometrical q jets are complete because the factors have degree at most two in q.

Compactify y=t/(1−t). Divide each y coefficient by its Bernstein binomial. On each of [0,2/9],[2/9,4/9],[4/9,8/9] in η, use exact Bernstein ranges for the three retained q jets and add the uniform q-tail interval. This bounds each compact t coefficient uniformly for the full q tube and each η cell. After independent positive normalizations and outward rounding, 32 exact t panels integrate the original full signed stripped kernel (dyadic lower and upper root bounds for the Jacobi weight and Ψ factor), not a sign surrogate. The lower bound is strictly positive in all three η cells. The physical prefactor is C W sqrt(q)(1+W)^(-9/2), C<0, so S(W,qW)<0 for every 0<W≤8 on every valid ray. This closes the remaining width complement; the global count does not follow just from the two signs at 800 and 825.

Replay with AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS < PRIVATE_STREAM. Native GMP accelerates exact signed integer multiplications used for coefficient packing; the checker compares a large signed test product with Python's independent integer operation, and the underlying block packing is exact by its proven coefficient bound. It does not disclose signed coefficient arrays. The recorded run completed under 255 s and at half-width 2^(-120) printed derivative True and all three integrated lower signs +1. The previously staged deformed endpoints in the same tube are needed to close the bracket.

The independent cold replays reproduced all three compact signs, all five derivative slabs, and the full signed endpoint pair. The radius is explicit but extremely conservative.
