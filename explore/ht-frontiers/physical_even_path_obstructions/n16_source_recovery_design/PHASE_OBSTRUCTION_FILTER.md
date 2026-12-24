# A correlated obstruction filter for future complete HT source phases

This is a conditional exact enclosure strategy, not a claim that the next loop order repeats an earlier phase. At fixed loop count the normalized signed polynomial is A(w,y)=E P(w+yX), X≥0 supported in [0,2], E X=1, with exact uniform-sum moments. Write s=w+y, H=Σ_(k≥2)c_k E(w+yX)^k, hence A=c₀+c₁s+H. Keep unknown coefficient intervals directed. A candidate interior fold A=A_w=0 requires exactly
  (c₀,c₁)=(s H_w−H,−H_w).
A boundary degeneracy B(y)=B′(y)=0, B=A(0,y), requires exactly
  (c₀,c₁)=(y H_y(0,y)−H(0,y),−H_y(0,y)).
Failure of simple transverse crossing through the boundary can also occur when B(y)=A_w(0,y)=0, obtained by the first equations at w=0. In all these formulas the higher coefficients vary jointly, not independently between the two coordinates.

## Compact search region

Assume the boxes certify c₀<0 and c₇<0. Put C_k≥|c_k| for k<7 and c₇≤−a<0. At t=w+y>0 use Z=(w+yX)/t, E Z=1, 0≤Z≤2. The nonnegative moments are increasing from order one onwards, by log-convexity or the monotonic Lp norms together with E Z=1. Thus E Z^k≤E Z⁷ for 0≤k≤7. Consequently
  A(w,y) ≤ t⁷ E Z⁷ [−a+Σ_(k<7) C_k t^(k−7)].
A rational large R with the bracket strictly negative excludes all roots for w+y≥R. Similarly, if c₀≤−b, then A≤−b+Σ_(1≤k≤6) C_k (2t)^k (dropping the negative leading term) is strictly negative for t in a sufficiently small rational interval. No numerical truncation in the Schwinger integral is involved. This makes all possible fold or tangency locations lie in a compact annular triangle, including the y=0 boundary extension where useful.

## Correlated local test

For a fixed (w,y), put m_k=E(w+yX)^k and d_k=∂_w m_k for an interior fold, or use y derivative at w=0 for boundary tangency. Each uncertain coefficient contributes an interval segment multiplying the single vector (m_k,d_k). The possible two-row response (A,A′) is therefore a planar zonotope. Writing centers p_k and radii ρ_k, exclusion of the origin is exactly the existence of a direction ℓ with
  Σ_k p_k ℓ·(m_k,d_k) > Σ_k ρ_k |ℓ·(m_k,d_k)|.
At a fixed point one may check only the normals to the zonotope generators, with both signs, when the zonotope is two-dimensional: these are its facet normals. Degenerate line/point cases require also a normal to the affine hull and the segment-end normals. This criterion is complete for the independent boxes at a given point and allows extra known linear coefficient correlations to be used by replacing the support function with the corresponding polytope support.

For a closed cell choose any rational separating direction validated over the cell. Equivalently, give the tensor Bernstein control coefficients of each scalar polynomial ℓ·(m_k,d_k); at each control combine the two rows for a given k first, then multiply by its single original c_k interval. Strict positivity of all controls certifies the cell. Subdivide rationally as needed. A finite cover certifies every point in the compact region when there is uniformly strict separation there; if some coefficient realization in the input box really has a fold or tangency, subdivision cannot invent a certificate. A cell that fails is only unresolved, not evidence of an actual fold.

## What a phase proof additionally needs

Exclude interior folds over the y-ranges of interest, isolate all boundary roots B=0, and certify A_w(0,y)≠0 there to get simple transverse entries. Use a certified sample root count at one y in each connected component, or track the signed count change across each entry using the sign of A_y/A_w. There is no escape at large source because of the compact bound. An explicit sequence of alternating strict signs of A at one y can conversely certify extra positive roots if an expected topology fails. A non-exclusion in an uncertain coefficient box or failure of an earlier sufficient gate is not such a witness. The strategy can work with wide low coefficients when their projected two-row combinations remain separated, and can identify exactly the combinations that need sharper directed data if they do not.
