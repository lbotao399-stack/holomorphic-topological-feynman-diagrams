
# Exact completed four-loop H=T=1 triangular prism for arbitrary sources

Use the directed edge order (01,02,12,34,35,45,03,14,25), with the gauge link 01. Take no extra current word and zero real momenta/displacement. This is the actual original four-loop prism, not a contact master in a boundary-only or H=2/T=0 sector. For columns i=0,1,2 set p_i=λ_i+λ_(i+3), q_i=λ_i−λ_(i+3); balance means Σp_i=0. Let det(f,g,h) mean the determinant with rows indexed by i and these three columns. Define

    D₁=det(1,p,p²q), D₂=det(1,p,q³), D₃=det(1,q,p³),
    D₄=det(1,q,pq²), D₅=det(1,q²,pq).

Then the complete original raw kernel equals

    π²/2520 * (113 D₁ − 36 D₂ − 36 D₃ + 44 D₄ + 83 D₅)
    + π⁴/40320 * (−192 D₁ + 55 D₂ + 55 D₃ − 73 D₄ −119 D₅).

For instance injections (−1,0,0;0,0,1) give exactly π²/90, a nonzero even-zeta value for an irreducible original non-series–parallel graph. Injections (2,−1,1;0,−3,1) give (116/105)π²−(11/84)π⁴, independently withheld from the five source fits.

## Source space and exact replay

A simultaneous permutation of the three columns permutes each of the two triangle-edge groups and the matching-edge group, so its induced edge orientation sign is the usual permutation sign. Exchanging top with bottom swaps three disjoint pairs of edges and is also odd. The complete degree-four source polynomial is therefore alternating in the three pairs (p_i,q_i) and odd under q↦−q. Monomial alternation puts it in the span of determinant columns with degree partitions (0,1,3), (0,2,2) or (1,1,2). Before balance their eight possible q-odd determinants are

    det(1,p,p²q), det(1,p,q³), det(1,q,p³), det(1,q,pq²),
    det(1,p²,pq), det(1,q²,pq), det(p,q,p²), det(p,q,q²).

Substituting p₂=−p₀−p₁, exact rational row reduction leaves dimension five with the displayed basis D₁,…,D₅. The accompanying quintet of source assignments evaluates independent rows on this space; all graphical coefficients are reconstructed exactly by solving that five-by-five rational system.

For each assignment, the replay forms the complete original Schwinger numerator via signed Wick cofactors and spanning-tree holomorphic currents, combines identical monomials, and checks full signed raw density against an independent grounded-Laplacian calculation at positive rational times (the first fit and held-out sources). At the first source there are 225,411 collected Schwinger monomials and 34,127 scalar orbits. Scalar integrations use planar Cremona duality: the prism dual is the triangular bipyramid with two independent trivalent satellites and a direct terminal triangle. Its position exponents are just the original integer Schwinger indices, and the pinned odd-dimensional three-terminal star/shape evaluator applies at q=15/2. Exact rational outputs in both π² and π⁴ channels were verified with the withheld source not part of the fit. No cutoff, numerical fit, or source limit is used. The script expects the pinned repository scalar module odd_three_point.py on PYTHONPATH.

The formula is for the unmarked graph. The separate complete four-loop arithmetic classification still applies to all ordinary current words, but does not specify each of their source coefficients.
