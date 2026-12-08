# Independent review: all 63 fourth-order eight-dimensional rooted kernels

## Verdict and exact scope

The complete fourth-order calculation in
`explore/taxonomy/8d-order-four/` is accepted in its stated cubic
`C^{4|1}` rooted sector. It gives all 63 rooted graph kernels, every
original source coefficient, and an explicit finite factorial formula
for every finite word of original currents. The 63 census bare values
and all 4,284 first-current entries are exact rational evaluations of
that formula. Every graph also has an explicitly integrated nonzero
source witness.

This does not close all four-loop theories on C4 or C5, compute a new
physical-color fourth-order square, or upgrade the existing all-order
Ward consequence from its recorded analytic status. The all-order sign
and rooted automorphism weights are inherited and receive no repeated
credit here. The new result addresses the previously open fourth-order
eight-dimensional graph/insertion sector of A1.

## Completeness and original sources

The independent tree enumerator starts from all nonisomorphic bulk trees
on 13 vertices, enumerates root-spoke placements modulo each tree's
automorphisms and tests every connected-subset sparsity inequality. It
produces 63 classes. Each resulting graph has 17 original edges and
four cycles; the root has degree five. Suppressing the ten bivalent
bulk vertices leaves the path of three trivalent bulk vertices, with
root connections of multiplicities two, one and two. The positive
series/parallel chart therefore covers every graph in this set.

The archived source-to-edge response has 17 times 13 coefficient
polynomials per graph. Every coefficient retains its original edge and
original vertex label. The exact conservation and voltage identities
prove equality with the grounded-Laplacian currents for arbitrary
balanced sources, including nonzero sources at trivalent vertices.
The restricted physical source choices in the numerical census do not
limit this polynomial identity.

## Determinant and integration proof

The chosen original loop-variable edges form a cotree. In reverse
reduction order, subtracting the later-loop differentials is a unit
triangular row operation. Its coefficientwise verification covers
every source, ratio differential and selected original loop current.
The change between cotrees is unimodular; its determinant occurs to
the fourth power. The original holomorphic Jacobian sign is therefore
the archived chart orientation, including where a particular census
source makes the density zero. A sign check at a few numerical points
alone would not have justified this assertion; the full-source row
identity supplies the missing proof.

Every current coefficient is multiaffine in the 16 independent ratios.
The j-th derivative column has no j-th ratio, so the determinant has
degree at most 15 in each ratio. A word of s currents raises this to at
most 15+s. Expanding the determinant and word, then applying the exact
simplex moment `product(alpha!)/(dimension+sum(alpha))!`, gives the
finite coefficient sum in equation (6) with its stated bounds. This is
an evaluated scalar formula with no residual period integral. It is
homogeneous of source degree 16+s and absolutely convergent because
the domain is a product of compact simplices and the integrand is a
polynomial. The code retains every requested insertion exponent even
when a bare marginal vanishes.

## Independent replays

The full `algebra.py` command was replayed without `--write`. Both the
complete chart serialization and the saved algebra certificate matched
exactly, including the SHA-256 of the chart archive.

| Full-source certificate | Reproduced count |
|---|---:|
| Source coefficient polynomials | 13,923 |
| Nonzero coefficient monomials | 185,377 |
| Original conservation identities | 11,466 |
| Original voltage identities | 3,276 |
| Original-to-block differential-row identities | 52,416 |
| Tight local-block coefficient identities | 8,424 |

A separate archive scan rebuilt the graph/source records from the
independent enumerator, checked every original edge/current slot, and
rechecked all 3,528 integrated vertex equations using Python rational
arithmetic. No entries were omitted.

The direct original-current Jacobian, which does not use the local
chain determinants or their Laplace expansion, was independently
replayed on entry 13. Its 178,426 nonzero polynomial terms integrate to
the saved bare value `-1501601084527/22574039040000`; all 68 original
first-current components also agree exactly.

The direct determinant was additionally replayed at the explicitly
archived nonzero alternative sources for entry 63. Its 101,490 terms
give `2231024609/2322432000`, agreeing with the independent factorized
control. This checks that the zero census value of this graph is a
source degeneracy and is not treated as an identically zero graph.

The existing complete generation logs include the other nonzero
controls, all 136 first currents on entries 41 and 63, and four higher
current words. Those longer controls were inspected but were not all
regenerated in this review. The general-word conclusion rests on the
full polynomial proof above, not on extending these finite controls to
an unstated range.

No scientific, normalization or source-scope defect was found.
