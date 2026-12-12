# Complete original bulk evaluator review

Reviewed on 2026-12-09 against the original A5 condition: one evaluator for
every admissible bulk `(H,T)` graph through five loops, retaining its sources
and finite original-current word. The maximum remains three points. This is
an internal mathematical and implementation review, not external referee
approval.

## Exhaustive domain split

* The single-edge kernel is evaluated directly in the original convention.
* For positive loops and `T=0`, the new all-dimension holomorphic cube atlas
  supplies a complete rational interval sequence without constructing a
  global numerator. Every positive requested width is reached in finitely
  many steps unless the caller explicitly limits cells or refinement levels.
* For `T=1` and even loop number, the complete zero-momentum heat boundary
  at lower cutoff one and infinite upper cutoff is the original local
  integral by exact homogeneity. The local wrapper applies the full Fourier
  phase, including the sign at two loops. Its original all-sector tail bound
  fixes a finite domain before complete refinement.
* For `T=1` and odd loop number, and for `T>=2`, the existing original
  Gaussian-form identities give exact zero in the declared local bulk
  domain. Their universal proof was independently reviewed in the preceding
  period-theorem recovery; no repeated C3 credit is assigned.

The dispatcher retains finite reductions and exact scalar periods when
available. A global-numerator budget failure now selects the complete
integral, and default finite-period failure also selects that route. Explicit
legacy series options retain the caller's chosen bounded polynomial series.
`route="circuit"` directly constructs the complete original integral.

The chain-subset admissibility check is exhaustive through five loops:
a bridgeless reduced core has at most twelve nontrivial chains at these
orders. Every source row, including a supplied root row, and every current
slot is validated. This proves coverage of the original gate, rather than
only coverage of the examples in the tests.

## Holomorphic proof and independent checks

The positive-tree charts partition the complete positive projective
resistance space by the minimum-spanning-tree criterion. All normalized
tree weights are nonnegative monomials with a unique constant term one.
Thus every original current, its derivative and every inserted current
word is continuous on each closed cube, with a denominator at least one.
The full current Jacobian gives the original density. Row-multilinearity
bounds remain valid at singular midpoint matrices. Uniform interval
refinement on finitely many complete cubes proves finite-step termination
for any positive rational width.

The odd-dimensional orientation was derived independently from the
fundamental-cycle Kirchhoff equation. It includes the original tree
incidence sign, cotree permutation, component/loop row transpose and
projective monomial orientation. Omitting these factors fails the tests.

The primary replay covers 22 graphs and 65 original points: 7,852 complete
current-derivative entries, 433 original density cofactors, 16 detected
odd-dimensional sign mutations, full small-atlas integrations in dimensions
one through three, polynomial-budget fallback and a 100-fold repeated
original current. The one-dimensional complete enclosure attains width
`1/128`, which is below the requested `1/100`, using 1,022 cumulative cells.
An independently authored adversarial replay checks 20 complete graph
atlases under edge permutations and reversals: all 244 charts, 3,824 original
current entries and 1,396 cofactors. Eighty nonzero odd-dimensional chart
controls reject the old two-dimensional orientation formula.

## Fourier proof and independent checks

The original cycle inverse, full real Wick sum and complete holomorphic
determinant give the full finite-cutoff Fourier density. The grounded-vertex
reference uses a different cycle tree and reconstructs all covariance
contacts independently. The replay covers 16 graphs through five loops,
72 density evaluations, 250 marked cofactors, 22 detected removed-contact
mutations, eight separate polynomial comparisons and 24 box-contained
exact-point controls. Complete nonzero higher-loop integrations are compared
with independent global-polynomial enclosures.

The full bigon boundary reaches the requested finite width `1/100`, with
exact attained width `9353734084840491/1152921504606846976`, in 512 cells.
Its unbounded counterpart reaches width below `1/8` in 1,152 cells, with
the explicit exterior tail `1/64`. Both use independent analytic primitive
controls. Removing a face or failing to retain the original current word
does not pass the corresponding checks.

The additional local verifier tests 30 nonzero original densities, all 202
marked cofactors, 30 exact scale identities and 30 interval controls in
holomorphic dimensions zero through three at two and four loops. The
three-parallel-edge local kernel is independently integrated to `+pi`.
Its complete unbounded enclosure is strictly positive; dropping its Fourier
phase instead gives a strictly negative interval. The source proof and
original convention determine this normalization, not a fitted test value.

Root replay of the original Fourier controls passes. All twelve existing
bulk-dispatcher tests and all six new Fourier API tests pass after the
dispatcher integration. The preceding five momentum-regression tests also
pass. The checks and full receipts are linked from the two calculation
directories.

## Score decision and remaining scope

Accept A5 **2.5 to 3**, completing the unchanged original bulk evaluator
gate. No A1, A2, A4, C1 or C3 credit is repeated. Finite transcendental
expressions, efficient generic complexity, individual census values and
defect amplitudes are separate requirements and are not inferred from a
convergent integral evaluator. This review does not score the ongoing
twistor census or the five-dimensional counterterm calculation.

[All-dimension proof and exact receipt](../../explore/circuit-general/holomorphic-cube-api/README.md)
· [Fourier and local proof](../../explore/circuit-general/bulk-fourier-api/PROOF.md)
· [Complete scalar-descendant review, scored separately](2026-12-09-scalar-descendant-review.md)
