# Compiled unique-shell algebraic theorem and a two-pair extension

Use the same normalized paired scalar torus contrast (actual minus the specified real average of lateral Laplace integrals), primitive independent integer sources a,b, nonzero real algebraic covector d, and fixed algebraic SPD Gram. No source-pairing prescription is required. Statements below concern the first geometric reciprocal shell; action is Poisson exponent 2π times the corresponding reciprocal length. Relative jet index j has physical power j+1/2 in these conventions.

## Complete unique shortest classification

Choose the unit frame of the unique shortest unoriented pair; the longitudinal integer projections are n,j. Both cannot be zero by independence.

* **Distinct nonzero absolute projections:** the shortest action survives by relative jet 24. The top-phase rational generator has a genuine isolated pole, then its degree-28 common denominator and degree-24 numerator, combined with transcendence of π, bound the first nonzero physical jet. This includes equal norms and arbitrary nonzero algebraic d. Dependencies: hepp_HT_torus_distinct_algebraic_24jet_rational_generator_bound.md and the unconditional pole-isolation completion hepp_HT_torus_distinct_top_generator_pole_nonvanishing.md.
* **Exactly one zero projection:** the shortest action survives by S4. Exact repeated-face plus distinct complementary group formulas give S4=C0+(2πN)²C2, and the rows (S2,S3,C0,C2) have rank 2 for every B²≠0 by the rational Gröbner certificate. No invisible exception in the algebraic scope. Dependency: hepp_HT_torus_zero_projection_unique_shortest_rank_four_jet.md.
* **Same nonzero projections:** if source norms differ, survival by S2; if equal, survival at S1 iff the longitudinal covector component is nonzero. Otherwise transverse reflection exchanges the sources and negates d, killing the entire axis exactly.
* **Opposite nonzero projections:** if source norms differ, survival by S3; if equal, survival at S2 iff the transverse covector component is nonzero. Otherwise transverse reflection exchanges the negatives of the sources while fixing d, killing the entire axis exactly.
  The last two bullets hold for arbitrary real Gram and covector, not just algebraic, by exact finite-rank formulas in hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md.

These exhaust the projection labels for a unique shortest pair. In the exact reflection exceptions there is no geometric-shortest contribution; a later action is not asserted (the full contrast can vanish under a lattice reflection). Otherwise the strict larger-length gap and exact massless/Laplace matching transfer the finite nonzero jet to the fixed-shape contrast. Nothing here asserts uniformity in moving geometry.

## Two distinct-label tied shortest pairs with a pole that cannot be shared

Suppose exactly two unoriented pairs are tied for shortest length λ, and in each frame both source projections are nonzero with distinct absolute values. Normalize both frames to λ=1 for coefficients, so physical powers and K=2π agree. For each pair and each source i, write its label n_i, normalized source norm M_i, and consider the signature (M_i,|n_i|). Suppose some signature, with a source having nonzero transverse projection in its frame, occurs on only one of the two pairs. Then the **sum over both shortest pairs** retains the geometric action by jet 52. This sufficient condition requires no prescribed covector or unimodularity.

Proof: choose the source with unique signature and nonzero transverse component. The isolated-pole proof for that pair gives a genuine pole of its top generator at z=−i/(n_i±i A_i), off the imaginary axis. Its modulus is 1/√M_i and its imaginary part in absolute value is |n_i|/M_i. Thus every q_c pole in the other frame is excluded by the unique signature. All other denominator poles in that frame lie on the imaginary axis. The sum of the two top generators therefore has a genuine pole. Using the product of their separate degree-28 denominators gives degree ≤56 and numerator degree ≤52. The same algebraic Laurent-polynomial argument separates the nonzero top Fourier coefficient from all lower powers of π, so some genuine full-shell jet of order ≤52 is nonzero. This proves the transfer through a tie only in the stated pole-separated case.

A natural sufficient criterion not involving any generator computation is:
1. the source norms are unequal;
2. the sources are not orthogonal;
3. both pairs obey the above distinct-label assumptions.

Indeed if both sources had equal absolute projections in the two axial frames, each source would lie on either the sum or the difference line of the two geometrical unit directions: equality of squared projections factors into the two linear alternatives. The directions are genuinely distinct and not opposite; their sum and difference lines are orthogonal. Independent sources would have to occupy different lines, making them orthogonal, contradiction. So some source has different absolute projections. At most one of those projections can have zero transverse component, and different source norms prevent the other source from sharing its signature. This proves the natural sufficient criterion. Equal norms are also allowed when one of the two absolute-label sets has an unmatched member with nonzero transverse projection.

When both signatures are shared (for example, a geometry exchanging equal-norm sources), matched poles may cancel and no assertion is made here. Nor does this proof include a resonant tied pair or a shortest triple. The original one-/two-/three-pair no-gap theorem for fixed prescribed sources is a different, more specific result.

As an exact non-unimodular example take reciprocal Gram G=[[1,1/4],[1/4,1]], sources a=(2,1), b=(1,3), and e.g. d=(1/5,−2/5). The only shortest pairs are the two coordinate directions, since all other nonzero integer vectors have squared norm ≥(3/4)(p²+q²)≥3/2. Their projected labels are (2,1) and (1,3). The source Gram is G^{-1}; squared source norms before its scalar factor 16/15 are 4 and 17/2, and mutual product is 13/4. The sources are primitive of index five. The theorem therefore gives a concrete tied index-five example (with the original rational pairings if desired) and in fact applies for any nonzero algebraic d at this example.
