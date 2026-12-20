# Complete four-loop arithmetic classification for ordinary H=T=1 Laman kernels

Work at zero real momentum/displacement, arbitrary balanced holomorphic injections, and arbitrary finite ordinary edge-current words. In raw normalization, **every** original four-loop Laman kernel lies in π² Q[sources] + π⁴ Q[sources]. This is an arithmetic classification, not a claim that all graph-specific source coefficients have been evaluated. The unique series–parallel graph class whose scalar beta prescription would allow π⁴ is in fact identically zero for all these marked kernels, by the independent fully eared vanishing theorem. Thus every nonzero four-loop series–parallel graph here is π² times a rational source polynomial.

## Exact finite graph classification

Four loops means six vertices and nine links. Enumerating every labeled six-vertex nine-link graph, testing the full Laman subset bound, and quotienting by vertex permutations gives 3,355 labeled graphs in 13 isomorphism classes. A deterministic reduction repeatedly combines parallel links first, otherwise contracts a degree-two series vertex, until a single edge or an irreducible simple core remains. In the table the π prefix is from the explicit series/parallel elimination only:

| Residual core | π prefix | Labeled | Unlabeled |
|---|---:|---:|---:|
| single edge | π² | 1095 | 4 |
| single edge | π⁴ | 120 | 1 |
| K4 | π | 1350 | 4 |
| W4 | 1 | 720 | 2 |
| K3,3 | 1 | 10 | 1 |
| triangular prism | 1 | 60 | 1 |

The standalone verifies reduction category and π prefix for every vertex relabeling, and identifies the unique SP π⁴ class with the triangle eared once on each edge. The residual simple core types also follow elementary degree counting: an unreduced loop-four core with six vertices has average degree three, hence is either cubic K3,3 or prism; with five vertices and eight links, min degree three forces W4 (K5 minus two disjoint links); with one parallel reduction a loop-three irreducible simple core is K4; at smaller loop rank no such min-degree-three simple graph remains.

## Why the arithmetic bound follows

After collecting identical Schwinger numerator monomials, true absolute convergence forces each remaining scalar monomial separately convergent, as in hepp_series_parallel_arithmetic.md. Its initial exponents are integers and its U pole half-integral; elementary series/parallel integrals are valid termwise and inherited half-parities are graph-dependent only. For a W4 residual no parallel reduction has occurred, so the indices stay integers and W4 is a direct three-terminal case (two opposite trivalent rim vertices, two direct spokes among the retained terminals). For K3,3 and prism, the pinned odd-dimensional three-point evaluation directly gives π² and π⁴. For a K4 residual exactly one parallel reduction has occurred, with exactly one half-integral index surviving and one π from the beta factor. The stored tetrahedron reduction with exactly one fractional index yields π and π³, giving the same overall π² and π⁴. These are the three-terminal scalar identities in the [pinned repository module](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/a2a2f09724735498075b8050a9ec0b02d33f87c7/explore/circuit-general/cores/odd_three_point.py). All indexing assumptions are checked at the level of collected conformally homogeneous scalar integrals, not before cancellation of duplicate numerator terms.

At two loops the nontrivial admissible book evaluation gives π times a rational source polynomial, and odd loop kernels vanish by the odd total centered real Gaussian Wick degree (finite holomorphic current words do not alter that degree). At four loops the current-coordinate fibers may nevertheless carry geometrically simple nontrivial elliptic differentials, even in graphs with exactly known nonzero complete even-zeta values. None of these statements decides odd zeta rationality or constitutes a general classification at six or more loops.
