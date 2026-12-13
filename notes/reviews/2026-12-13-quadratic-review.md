# Independent review of the sixth-order four-loop contacts

**The complete four-loop determining contribution passes this internal
review.** The [independent assembly](2026-12-13-quadratic-review.json)
agrees in all ranks and both period channels, including the separate
substitution of the three six-loop ladders into the known total. The
2,124 source and color modes cover 66,000 permuted placements. All 400
coupling tests and 100 integrated planar comparisons pass. The 2,847,874
weighted scalar requests are counted from the receipts. Complete
separate scalar replays here cover two primitive graphs.

The [new calculation](../../explore/five-d-cs-costello/order-six/quadratic/README.md)
uses the original determining evaluation. Each of the 50 graphs carries
ten squared insertions and 45 pairs at distinct vertices. The three
series-parallel graphs already had 165 integrated placements. The
remaining 47 graphs account for 2,585 placements. The review distinguishes
the complete four-loop sector from the full sixth-order cubic, which
still requires the bare six-loop integrals.

## Absolute convergence before summation

For the nine core resistances let \(U\) be the spanning-tree complement
polynomial, and let \(h_e\) be the number of bivalent vertices in chain
\(e\). Before splitting integration the bare rational polynomial over
\(U^{11/2}\) has resistance degree nine and separate degree at most two.
The [bare proof](../../deepen/o3/higher_orders/four_loop_reduction/README.md)
works with the splitting parameters fixed in the interiors of their
simplices. Thus it holds coefficientwise in those parameters by polynomial
identity. The grid of \(3^8\) nodes in the chart fixing the last
resistance to one determines every coefficient. Homogeneity recovers
the ninth exponent.

The [support replay](verify_20261213_bare_support.py) calls the production
bare interpolation before forming any insertion, taking a union over all
70 splitting monomial positions and all twelve source directions, even
those with zero net color. It builds the graph ranks and spanning trees
separately by connected components. Write \(b(S)\) for the cycle rank of
a nonempty proper core edge subset \(S\). For each bare exponent
\(a_e\) set \(\alpha_e=1+h_e+a_e\). The
[complete check](2026-12-13-bare-support.json) finds 36,345 distinct
graph and resistance-power pairs and verifies 7,176,791 inequalities
\[
 \sum_{e\in S}\alpha_e-\frac{11}{2}b(S)\geq \frac12
\]
on cyclic subsets. Positivity covers the forests.

By the bordered determinant formula for an inserted momentum bracket,
its product with \(U\) is supported on four-element cycle bases.
Indeed the top four rows are sums of rank-one terms proportional to
the corresponding cycle columns. Selecting the four resistances
factors out the determinant of those columns. Each basis complement
is a spanning tree. Its intersection with \(S\) has at most
\(|S|-b(S)\) edges, so the basis contains at least \(b(S)\) edges
of \(S\). All 722,202 basis inequalities pass. For two chosen bases,
possibly equal, the exponents rise by the two indicator vectors,
while the denominator power rises to \(15/2\). The same strict margin
survives. This argument holds before the simplex integrals, signed color
sums and scalar symmetries, including coefficients that cancel at those
steps. The splitting variables have bounded domains and polynomial
dependence.

## An identity for arbitrary conserved currents

Number the vertices as in the original archive and write \(L_v\) for
the determinant of the first two incoming momenta at vertex \(v\).
Fix a permutation of the four external fields and take the coefficient
of \(N^4\) on the cyclic matrix units. Denote its bare color by \(c\)
and its color with anticommutators at \(v,w\) by \(c_{vw}\). At the
four external positions let \(p_i\) be the momentum of the field carrying
the \(i\)-th matrix unit, in cyclic order. Write \([p_i p_j]\) for
their two-dimensional determinant. Then
\[
 c\sum_v L_v^2 + 2\sum_{v<w} c_{vw}L_vL_w
 = c\left(\sum_{i<j}[p_i p_j]\right)^2.
\]

The [direct polynomial proof](verify_20261213_planar.py) chooses three
free external vectors and four free chord currents, solving conservation
along a spanning tree from leaves to root. This parametrizes every
conserved flow on the original thirteen edges. Each side is bihomogeneous
of degree two in each of the two lists of seven coordinates. Comparing
all \(\binom82^2=784\) monomial positions per assignment proves the
identity. The [receipt](2026-12-13-planar.json) covers 940,800 positions
in 1,200 assignments. The bare coefficient is nonzero on eight assignments
each for graphs 0, 3, 12, 16, 23 and 35.

On the determining input the phase is
\(1+1-2-1+2+0=1\). Thus the integrated square channel plus twice
the pair channel at rank four must reproduce the independently computed
[order-five planar value](../../explore/five-d-cs-costello/order-five/README.md).
The channel identity tests both period coefficients on every graph.
The sixth-order coupling factors remain distinct and must be applied
separately.

## Scalar and normalization checks

The [assembly checker](verify_20261213_quadratic.py) multiplies the
external matrix units using consecutive Kronecker deltas for each trace
word. For all 24 assignments it computes the sign and all six minors
of the four sources, identifying a minor vector with its negative.
This groups exactly the direction swap of the chosen momenta. The
four-loop density and two insertions together have determinant weight
six, so that swap preserves the geometric value. This gives a direct
comparison of each physical weight vector against the calculation,
including positions of weight zero. The archived physical contraction
tensors are shared inputs.

The coefficients before the two couplings have degree at most four in
the rank \(N\), with even powers only. Evaluate both period channels at
\(N=4,5,6,7\), multiplying the square and pair sectors by
\(-(3N^2+10)/20\) and \(-N^2/4\), respectively. The resulting
polynomials of degree at most three in \(N^2\) are determined by these
four values. To check the assembled detector, start from the
[previous checkpoint](../../explore/five-d-cs-costello/order-six/current_checkpoint.json),
subtract its three series-parallel four-loop terms, and add the full
four-loop contribution and three six-loop ladders. Each change uses the
original determining divisor 64 exactly once.

The original three series-parallel graphs were recomputed with the
new method. All 3,960 old geometric values were recombined using the
matrix-unit trace deltas. Every one of the 165 old physical placements,
both sector totals per graph, and all combined rank coefficients agree.
For two simple primitive graphs the [separate replay](verify_20261213_primitive.py)
replaces the new batched scalar calculation by the original graph-classifying
worker. All 26,388 weighted scalar requests on
[prism graph 11](2026-12-13-primitive11-review.json) and all 27,076 on
[bipartite graph 39](2026-12-13-primitive39-review.json) give the same
sector sums, stream hashes and assembled values. Graph 39 uses the
original edge order. In the batched code the canonical bipartite vertex
order is mapped to original vertices \((0,2,4,1,3,5)\), giving edge
indices \((0,1,2,3,5,6,4,7,8)\). The original equality guard caught
the different ordering before any bipartite record was generated.
The replay covers the corrected map. This exercises
a different scalar implementation of the same three-point theorem and
uses the production numerator code.

The [signed orbit calculation](2026-12-13-six-loop-orbits.md) also
checks the three six-loop ladders and gives 42,139 remaining source
representatives on 4,368 bare graphs. The inherited cohomology and
determination theorem and the remaining primitive six-loop integrations
are outside the scope of this internal review.

## Reproduction

From the repository root run

```sh
python notes/reviews/verify_20261213_bare_support.py
python notes/reviews/verify_20261213_planar.py
python notes/reviews/verify_20261213_primitive.py 11
python notes/reviews/verify_20261213_primitive.py 39
python notes/reviews/verify_20261213_quadratic.py
```
