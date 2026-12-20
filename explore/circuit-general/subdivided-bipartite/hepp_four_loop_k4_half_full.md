
# Exact full bare four-loop graph with a fractional K4 residual

Use original edge order (02,03,14,15,24,25,34,35,45), first-link gauge t_02=1, orientation given by those directed labels. This is one of the four Laman six-vertex categories with a K4 residual after series/parallel elimination, and is non-series–parallel. At zero real sources and no extra word its complete arbitrary-source H=T=1 kernel is

    π² (16−π²) / 420 · λ₀ λ₁ (λ₂−λ₃)(λ₄−λ₅).

The six injections balance. This formula is the actual integrated Schwinger amplitude, not a particular Taylor coefficient or scalar surrogate.

Vertices 0 and 1 are bivalent. Their two incident time variables enter the real metric only through their sum, while their split affects the holomorphic current only when that vertex injection is nonzero. Hence λ₀λ₁ divides the homogeneous source quartic. Swapping 2↔3 holds other vertices fixed and exchanges three pairs of original links; likewise 4↔5 exchanges three pairs (the link 45 is fixed as an unoriented link). Each is an odd projective orientation and neither changes the bivalent product. The remaining quadratic is therefore forced to be a constant times (λ₂−λ₃)(λ₄−λ₅). This symmetry argument is for the unmarked kernel, but the underlying arithmetic still applies to arbitrary ordinary marks as in the four-loop census.

At the rational balanced vector (1,1,1,0,−1,−2), that product is exactly one. The standalone expands the complete original forest/current/Wick numerator, verifies its signed value at a positive rational time point against independent grounded Gaussian covariance, and then integrates the collected monomials. Two series Betas contract vertices 0 and 1. The resulting added 4–5 link merges with the original 4–5 by a parallel Beta with one exact π factor, giving K4 on vertices 2,3,4,5 with exactly one half-integer index at q=15/2. The pinned tetrahedron evaluator of odd_three_point.py computes the two remaining scalar channels π,π³. Grouping by K4 automorphisms yields 572 nonzero scalar classes. The exact resulting rational coefficients are 4/105 on π² and −1/420 on π⁴, yielding the claim. All β steps and scalar terms are genuinely convergent after collection. Replay alongside pinned odd_three_point.py with SymPy; no quadrature or analytic extrapolation is used.
