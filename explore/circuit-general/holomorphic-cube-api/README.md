# Complete holomorphic integration in every dimension

`htk.holomorphic_cubes.HolomorphicCubes` integrates every original current
word on a connected admissible pure holomorphic graph. It extends the earlier
two-dimensional positive-tree atlas to every positive holomorphic dimension.
The construction retains all source components, spanning trees, cotree orders,
closed cube faces and original insertion factors. It constructs no global
current numerator and has no automatic construction or refinement budget.

From the repository root, with `PYTHONPATH=code`:

```python
from fractions import Fraction
from htk.graph import polygon
from htk.bulk_kernels import evaluate_bulk

integral = evaluate_bulk(polygon(2), [[1]], H=1, T=0, route="circuit")
answer = integral.enclose(Fraction(1,100), max_cells=10000)
assert answer.upper-answer.lower <= Fraction(1,100)
```

The optional `max_cells` limits a **complete** level; `max_level` limits the
enclosure refinement. Neither can turn a partial atlas into an answer.
`terms(last)` gives exact rational telescoping terms, full interval endpoints,
and a rigorous error on each partial sum. `interval(level)` directly encloses
the entire original integral. The original graph, sources and word remain
available on the returned object.

The unified dispatcher preserves its finite polynomial and scalar-period
routes. An expanded-numerator budget failure now returns this complete
construction. Missing finite scalar periods also select it unless the caller
explicitly requests the older bounded polynomial series. `route="circuit"`
or `route="series"` without legacy options constructs the complete integral
directly. The paired real-direction implementation is documented in
[`../bulk-fourier-api/README.md`](../bulk-fourier-api/README.md).

## Original current formula and full cube coverage

Use the original graph conventions, with `H` holomorphic directions, `n`
loops and `N=H n+1` ordered edges. Every spanning tree and every ordering of
its `n` complementary edges gives one cube. Order the complementary
resistances increasingly and fix the largest to one. A tree resistance is
its own cube coordinate times the smallest complementary resistance crossing
its fundamental cut. The remaining `n-1` coordinates are the successive
complementary-resistance ratios. There are exactly `N-1` coordinates.

Kruskal's cycle criterion says that this region consists precisely of the
positive resistances having the chosen minimum spanning tree and cotree
order. These regions cover positive projective resistance space, and their
interiors are disjoint. Ties occur only on measure-zero boundaries. No
spanning tree or ordering is omitted.

The normalized Kirchhoff polynomial is the sum of the cotree monomials of
all spanning trees divided by the chosen cotree monomial. Each exponent is
nonnegative: the minimum-tree exchange inequalities compare every cotree
weight with the chosen one, including each successive ratio. The chosen
tree supplies the unique constant term one. Consequently the denominator
is at least one on the entire **closed** unit cube.

The positive spanning-tree identity writes every original electrical current
as the weighted sum of the complete original tree currents divided by this
denominator. This identity follows either from the matrix-tree theorem with
one differentiated source or directly by Cramer's rule in the grounded
Kirchhoff equations. Its numerator and denominator are polynomials on the
closed cube. Every current and every derivative of a current is therefore
continuous there. This statement holds separately for every one of the `H`
source components; it does not impose relations between their values.

The original holomorphic form is the exterior product of the derivatives of
the cotree currents. It has exactly `H n=N-1` factors. Its signed determinant,
multiplied by **every** original insertion factor, is the full cube integrand.
There is no division by a current determinant, so its zeros cause no
singularity. In particular the proof establishes absolute convergence
directly, before any expansion into individually divergent scalar terms.

## Orientation in odd and even holomorphic dimension

The original density uses the positively oriented cycle basis and component-
first row order. The cube determinant uses the specified cotree order and
edge-first row order. In the repository notation its exact conversion sign is

\[
\det[\boldsymbol 1,\text{time exponents}]
\;(-1)^{Hn+\binom H2\binom n2}
\bigl(\sigma_{\mathrm{tree}}\,
\operatorname{sgn}(\text{cotree order})\bigr)^H.
\]

Here the first determinant is the orientation of the original projective
monomial map and equals `+1` or `-1`; `sigma` is the existing oriented tree
incidence sign from `Graph.sigma`. The cotree permutation is measured from
increasing original edge order. These quantities are evaluated from the
original graph, rather than inferred from a sample integral.

To derive the sign, differentiate the original Kirchhoff equation in a
fundamental cycle basis. In each source component, the cotree-current
derivative is minus the inverse resistance matrix times the original
cycle-current one-form. The `H` inverse matrices give `U^(-H)` and the minus
signs give `(-1)^(H n)`. Changing component-first to edge-first order gives
`(-1)^(binom(H,2) binom(n,2))`. Changing the cycle orientation and cotree order
gives the final factor to power `H`. The original projective orientation
accounts for the first determinant. For `H=2` the expression reduces exactly
to the previously implemented sign. For odd `H`, the tree and cotree signs
are necessary and cannot be dropped.

## Complete rational integration and termination

On each closed cube, the tree-weight expression provides rational interval
extensions of every current and every derivative. The denominator interval
has lower endpoint at least one. The determinant enclosure uses full row
multilinearity, including at singular midpoint matrices. All inserted
current factors, including repeated factors, are multiplied before
integration.

At refinement level `j`, divide **every** coordinate of **every** cube into
`2^j` equal pieces. Evaluate the complete interval integrand on each cell
and multiply by its exact positive volume. Summing all cells on all charts
gives bounds on the original integral. All endpoints are rational.

Every expression is uniformly continuous on each closed cube. Finite sums,
products, the constant-one division and the determinant enclosure have
interval width tending uniformly to zero as the cell diameters decrease.
There are finitely many complete charts. Hence the sum of the interval widths
tends to zero. Every positive rational requested width is attained after
finitely many levels if no explicit user limit is imposed. This is a proof
for arbitrary `H`, graph size and finite insertion degree, with no claim of
an efficient complexity bound.

Exact midpoint sums telescope to the integral. Intersecting successive
complete enclosures makes the reported bounds monotone while keeping their
full scope. The reported error is the larger distance from the midpoint sum
to the two enclosing endpoints.

## Independent checks

Run `python explore/circuit-general/holomorphic-cube-api/verify.py` for the
read-only replay. The verifier reconstructs current derivatives by
differentiating the original grounded vertex equations. It checks every
original current and derivative at its selected positive points, all
omitted-edge density cofactors, original orientations, and singular cube
boundaries. Separate scalar integration controls test complete small
atlases and repeated current words. The exact receipt records coverage;
finite controls supplement the all-dimension proof above.

The admissibility check in `evaluate_bulk` exhausts all chain subsets through
five loops. This construction and the complete local real-direction route
remove the global-numerator restriction from that original bulk domain.
Finite zeta reduction, defect amplitudes and practical scaling retain their
separate scopes.
