# Exact practical half-percent endpoint-sign tube

For every q∈[199/200,201/200], the actual conditional amplitudes satisfy
  S(800,q·800)<0<S(825,q·825).
Hence every such ray has at least one positive sign-changing root in (800,825). This theorem is about full signed fiber integrals. It does not yet claim one root, simplicity, or global uniqueness for this practical q tube; those stronger conclusions currently follow for the independently smaller certified tube.

## Exact bivariate signed shape

Set q=1+h/200, h∈[-1,1], and T=W y. The projective representative scaled by 200 is (200,200 W y,200 W,W(200+h)); all scales are positive. For each of the two fixed W endpoints the exact signed numerator is reconstructed as a polynomial in y,h with the original degree-24 triangular mixed Newton projection of seven raw radial channels (325 integer values, four extra off-grid holdouts), followed by the original signed padded determinant contractions. No δ-tail estimate or interpolation of signed numerical sample integrals is used: this is an exact full polynomial in h. The geometry Ψ,L,Q is likewise polynomial. Their compactification y=t/(1−t), coupled to sqrt(y), gives the fixed Jacobi factor sqrt(t)(1−t)^(7/2). The actual physical prefactor on positive rays is negative; removed geometric/integer normalization factors are all positive.

The h-axis (equivalently p=(h+1)/2) is subdivided by exact Bernstein de Casteljau. On each complete h cell use coefficient intervals uniform in h for the compact numerator and three denominator polynomials in t. All denominator guards are positive. Numerical-sized outputs are signs, not substituted decimal values.

## Certified endpoint Taylor integrals including signed cancellation

On each t panel take the ordinary product-range integral as a fallback. On panels with both endpoints internal to (0,1), also use a linear Taylor enclosure for the strictly positive factor
  K(t)=t^(1/2)(1−t)^(7/2)/(Ψ(t)^(39/2)L(t)^15Q(t)^12).
Use exact root enclosures at the two actual endpoints and an interval bound on |K''|. For the latter, bound |(log K)'| and |(log K)''| using positive factor lower bounds and exact Bernstein first/second coefficient differences for Ψ,L,Q and explicit t and (1−t) lower bounds. Then |K''|≤K_max (|(log K)'|²+|(log K)''|). The error of the line interpolating the two endpoint values is at most h_panel² sup|K''|/8, uniformly in the h cell. Multiply this error by the rigorous integral bound for the absolute numerator (average of the absolute Bernstein coefficient hulls times panel length).

For the linear interpolation itself take the exact signed numerator moments against both affine hat functions. A degree-n Bernstein basis element has normalized panel integrals (n+1−j)/[(n+1)(n+2)] and (j+1)/[(n+1)(n+2)] against the two hats. Their signs are preserved by interval multiplication with the positive endpoint K enclosures; no absolute replacement for the signed main terms. Intersect this Taylor bound with the direct range bound. Boundary t panels use the direct enclosure because the Jacobi factor can have a fractional derivative singularity. Round outward at every square-root and final panel accumulation. Cover all panels and sum, so the end result is explicitly a sign of the full conditional integral.

For W800 the exact complete q cover has four equal cells of level 2 and inner depth 8 (256 t panels each). For W825 the exact complete cover has cells (level,index) (4,0),(4,1), then (3,1),…,(3,7), all at inner depth 10 (1024 t panels). The relevant stripped lower signs are positive at W800, stripped upper signs negative at W825. No unresolved h cell exited either replay.

Replay CLI AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS POINT < PRIVATE_STREAM, separately POINT=800 and 825. Native GMP accelerates exact signed Kronecker integer multiplication within the same known coefficient-bound scheme; it does not define the inequalities numerically. Both checked replays exited successfully under their caps and printed full half-percent coverage.

## Independent replay

At W=800 the four complete depth-two shape cells all passed at 256 t panels. At W=825 the original directed run recomputed and passed the two depth-four cells (4,0),(4,1) and two depth-three cells (3,1),(3,2) before its wall guard. A separate fixed-cell replay independently rebuilt the exact bivariate signed polynomial, then passed the remaining depth-three cells (3,3) through (3,7), using the same interval integrator with 1024 t panels and actual signed upper bound <0 for each cell. The two depth-four cells occupy the first depth-three cell exactly, and the other seven depth-three cells fill the remainder. This shows the whole closed q band has no uncovered cell. The wrapper asserted there were no bad cells for the W=800 replay. A practical-width derivative bound is a separate result and is not needed for this existence theorem.
