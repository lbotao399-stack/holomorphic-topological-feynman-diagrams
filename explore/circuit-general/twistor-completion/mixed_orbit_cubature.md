# Exact triangle and four-interval cubature

The original chain fraction integral for the relevant five-loop graphs has
one triangle and four interval factors. The contracted current determinant
has total fraction degree at most nine and degree at most four on each
chain. Every source and current determinant entry is retained.

The original product rule has 810 nodes. The previously used total-degree
rule has 474 nodes. The rule in `mixed_orbit_cubature.py` has **378 nodes**,
all selected from the same original product nodes, with rational weights.

## Exact moment proof

Use barycentric coordinates on the triangle, whose sum is one. Write the
second and third elementary symmetric polynomials of those coordinates as
`e2` and `e3`. Permutation averaging of every polynomial of triangle degree
at most four is in the span of `1`, `e2`, `e3`, and `e2²`. Their exact
Lebesgue integrals, including the triangle volume, are

| Polynomial | Degree | Integral |
|---|---:|---:|
| `1` | 0 | `1/2` |
| `e2` | 2 | `1/8` |
| `e3` | 3 | `1/120` |
| `e2²` | 4 | `1/30` |

These follow directly from the beta integral: the monomial with barycentric
powers `(a,b,c)` integrates to `a! b! c! / (a+b+c+2)!`.

Center each interval coordinate at its midpoint. The original three Gauss
nodes have displacements zero and plus or minus one half the square root
of `3/5`. Their noncentral total mass is `5/9`. Both the product measure and
the new rule are invariant under each interval sign reversal and under
permutations of the four intervals. Odd centered powers therefore vanish.
On the noncentral nodes, a fourth power is `3/20` times the second power;
the same equality holds for their exact interval moments. Thus a nonzero
even moment involving `k` distinct interval coordinates reduces to the
probability that these `k` coordinates are noncentral.

For an interval orbit with exactly `j` noncentral coordinates, this
probability is `binomial(j,k)/binomial(4,k)`. The relevant `k` values are

| Triangle factor | Required interval support sizes |
|---|---|
| `1` | `0,1,2,3,4` |
| `e2` | `0,1,2,3` |
| `e3` | `0,1,2,3` |
| `e2²` | `0,1,2` |

Every larger support violates the total-degree bound nine. Repeated even
powers give a subset of these same equations. These are sixteen exact
rational equations, and they cover every polynomial in the claimed space,
after the stated finite symmetry averages.

The four triangle node orbits, in order, have sorted barycentric coordinates
`(1/7,1/7,5/7)`, `(1/7,3/7,3/7)`, `(1/5,1/5,3/5)`, and `(1/3,1/3,1/3)`.
Their multiplicities are `3,3,3,1`. `ORBIT_WEIGHTS` records the total weight
of each retained pair of a triangle orbit and an interval support orbit.
Each of its nodes receives that weight divided by the product of its
triangle multiplicity and `binomial(4,j) 2^j`.

For each of the sixteen rows, the sum of the retained orbit weights times
the corresponding triangle value and the interval support probability
equals the displayed triangle integral times `(5/9)^k`. This proves the
whole cubature rule over the rationals. Reduction modulo any accepted
splitting prime preserves these identities when their denominators are
units. The finite-field sampler already enforces these denominator and
splitting conditions.

## Scope and validation

This is an exact integration formula, independent of the values of the
original sources. It applies only to one triangle and four intervals with
the stated degree bounds. Other chain profiles retain the previously
verified rule. It does not lower the degree of the physical polynomial,
drop source components, or change the coefficient reconstruction bound.

`mixed_orbit_controls.py` verifies the sixteen equations over the rationals,
checks the six-loop fallback on an explicit original graph with this same
chain profile, and compares source-complete graph samples with the original
scalar sampler. A fresh complete coefficient reconstruction compares the
optional rule with an archived original polynomial. The independent
`notes/reviews/verify_20261212_mixed_cubature.py` verifies all 3,325 bounded
monomials from the explicit original rational triangle coordinates and
interval sign reflections.

The optional sampler selects this rule only at five loops in three
holomorphic dimensions. In particular, a sixth-loop graph with the same
chain dimensions retains the established cubature: its chain degree may
be five and is outside this argument.

`mixed_orbit_optimality.py` examines all 4,845 sixteen-column subsets of
the twenty original orbit columns. The complete moment matrix has rank
sixteen; 3,612 subsets are invertible. The minimum support cost is 378
nodes, attained on one distinct orbit support. This is a minimum only
within the fully symmetric rules on these original twenty orbits. To see
that the enumeration includes a minimum even when some solved weights
vanish, eliminate a dependent active column by shifting weights along a
rational null vector until one becomes zero. This never adds a node.
An optimal independent active support then extends to a sixteen-column
basis, all of which were examined without cost pruning.

The optional generator is separate from the original replay implementation;
existing case receipts and read-only replay dependency hashes remain intact.
