# Exact source-coefficient tomography with rational cuts of original HT widths

Use the strict even-path full-width fixed-source family (b4bf922), with ξ₀,g₀ fixed and every old width, return width and other original width unrestricted in its original positive range. The pure-source normalized signed polynomial P(Λ) is defined by the existing exact all-width reductions before performing the final cube expectation; in this strict family its degree is at most seven after the signed sector cancellation, and its top coefficient is nonzero by the calibrated definite all-even source result. Absorb all common graph/orientation factors consistently, the same on all the cuts below. We only use the exact positive-germ absolute Fubini argument, not contour continuation.

Let q₁=g₁/(g₁+t₁), and choose the cut q₁≤a, equivalent to the original-width inequality (1−a)g₁≤a t₁. Independent uniform cube coordinates, with y=1/g₀>0, give its normalized signed contribution
  A(a)=∫₀ᵃ E P(ξ₀+y(x+V_(m−1))) dx,
where V_(m−1) is the sum of the other independent uniform (0,1) variables. This is exact: the cut indicator is bounded and the previous geometric absolute Fubini remains valid. It does not neutralize the split variable's influence on Λ; it resolves that dependence by moving only the cut, not the source.

For a degree-d bound on P, A has degree at most d+1 and A(0)=0. Its leading coefficient is y^d[Λ^d]P/(d+1). Therefore the d+1 original domains q₁≤j/(d+1), j=1,…,d+1, give
  Σ_(j=0)^(d+1) (−1)^(d+1−j) binom(d+1,j) A(j/(d+1))
  = d! (d+1)^(-(d+1)) y^d [Λ^d]P .
For d=7 this is a known nonzero signed contraction of just eight genuine domains, with rational path-width ratios. The j=0 contribution is zero and the j=8 endpoint is the full graph. It is equally valid to rewrite the finite difference in terms of disjoint consecutive positive-width slabs: for slab ((j−1)/(d+1),j/(d+1)], j≥1, its weight is (−1)^(d+1−j) binom(d,j−1). This is a signed linear combination, not a positive isolation.

The same sample set recovers all of P. Interpolate A using its eight nonzero nodes and A(0)=0, then write H(z)=A′((z−ξ₀)/y), with prime referring to differentiation in the cutoff a. This equals M_y^(m−1)P(z) where M_y=(exp(y∂_z)−1)/(y∂_z), interpreted as a finite formal polynomial on this space. Its constant term is one, so its inverse is finite and unique because ∂_z is nilpotent. Hence the experiment is coefficient extraction even at one physical source. No differentiation of physical source parameters is required.

Eight nonzero distinct prefix cuts are information-theoretically minimal for universal extraction of the leading coefficient among degree≤8 polynomials A vanishing at zero. With fewer samples the monic polynomial z∏(z−a_j) times enough powers of z to have degree eight vanishes at all sample nodes but has nonzero leading coefficient. The map P↦A is onto this polynomial space by the same triangular inverse, so that obstruction applies to degree-capped source tomography, not necessarily to extraction aided by extra graph-specific identities.

More generally a genuinely positive linear combination of non-null original cube-domain cuts cannot isolate a positive-degree coefficient as a universal polynomial functional: acting on P≡1 gives a strictly positive cube integral, while coefficient extraction gives zero. Thus signs are necessary in that universal sense; no claim of inability to produce an accidental equality on one fixed graph polynomial is made.
