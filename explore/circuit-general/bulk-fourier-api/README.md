# One bulk entry point with complete Fourier boundaries

`htk.bulk_kernels.evaluate_bulk` now accepts the original balanced topological
Fourier momenta. Its local ultraviolet result keeps the existing return type
and normalization. With `boundary_cutoffs` it instead returns a complete
heat-boundary integral represented by convergent rational intervals.

The new calculation is the original-circuit fallback and its complete
integration algorithm. The earlier Fourier polynomial evaluator already
constructed the finite-cutoff integral when its global numerator fitted its
resource limits. The new route requires no such numerator. A failed polynomial
budget selects the circuit route and retains every heat face, Gaussian contact,
source component and supplied original-current slot.

## API

Run with `PYTHONPATH=code` from the repository root.

```python
from fractions import Fraction
from htk.bulk_kernels import evaluate_bulk
from htk.graph import polygon

boundary = evaluate_bulk(
    polygon(2), None, H=0, T=1,
    momenta=[[1]], boundary_cutoffs=(2, 14),
    fourier_options={"method": "circuit"},
)
answer = boundary.enclose(Fraction(1, 100), max_cells=2000)
assert answer.upper - answer.lower <= Fraction(1, 100)
assert answer.cells == 512
assert answer.phase_power == 1
```

The bounds enclose the **real coefficient of `i**phase_power`**. Apply that
phase to recover the original complex Fourier boundary. This distinction is
necessary already at two loops with one real direction: the phase is minus
one. Local calls without `boundary_cutoffs` retain the original local-kernel
normalization and return type.

All sources and momenta must be exact rational vectors. Non-root rows,
balanced full rows and vertex dictionaries are accepted. The full root row
is checked; extra vertices and components are rejected. A finite insertion
word consists of original `(edge, holomorphic_index)` pairs and keeps every
repeated slot.

For example, `momenta=...` without `boundary_cutoffs` computes the local
ultraviolet value, whose equality to the zero-momentum value was previously
proved. `boundary_cutoffs=(epsilon,None)` retains the unbounded upper heat
faces. In that case `enclose(width)` first chooses a rational finite cutoff
from the complete tail bound, then refines that fixed compact domain.

`interval(level)` computes all faces with a complete mesh. For an unbounded
object, it additionally requires `upper_cutoff=...` and includes the tail
outside that cutoff. The result is never a selected-cell partial integral.
`enclose` accepts optional `max_level` and `max_cells`; reaching either raises
`FourierBoundaryBudgetExceeded`.

The default `auto` route attempts the existing polynomial construction for
graphs with at most nine edges. Its polynomial-budget exception activates the
original circuit. Larger graphs use that circuit immediately. Explicit
`method="polynomial"` retains the caller's requested polynomial-budget error;
`method="circuit"` does not construct a global polynomial at all.

## Complete local fallback with one real direction

`evaluate_bulk(..., T=1, route="circuit")` now returns
`ExactLocalFourierKernel` at positive even loop number. The same object is
the automatic fallback after a missing finite scalar period or a global
numerator budget failure. It retains the original graph, sources and every
current word. Existing finite scalar routes remain available.

This object sets the real momentum to zero, integrates the complete
unbounded heat boundary at lower cutoff one, and applies the Fourier phase
`(-1)^(n/2)` to obtain the **original real local kernel**. Its returned
phase is zero. Every current is homogeneous of degree zero and the complete
density has degree minus the number of edges, including all repeated
insertions. Thus this boundary is exactly the original projective local
integral; the calculation does not replace it by selected heat faces.
[Proof and convergence](PROOF.md#6-the-original-local-kernel-with-one-real-direction).

`enclose(width)` gives its complete rational receipt with no automatic cell
or level limit. `interval(level)` requests width `2^(-level)`. An explicit
`upper_cutoff` instead uses `level` as the finite-mesh refinement and includes
the exterior tail. `terms(last)` gives an exact telescoping rational series
with a remainder bound at every reported term.

The independent original-local controls cover 30 nonzero complete
densities, 202 marked comparisons, 30 exact scaling identities and 30
enclosed original points at `H=0,1,2,3` and loop numbers two and four.
They include repeated and mixed original current words and the complete
four-loop bipartite graph. The original two-loop three-parallel-edge
integral is independently

\[
\frac12\int_0^\infty\!\int_0^\infty
 \frac{dt_0\,dt_1}{(t_0t_1+t_0+t_1)^{3/2}}
=\int_0^\infty\frac{dt_1}{(1+t_1)\sqrt{t_1}}
=2\int_0^\infty\frac{du}{1+u^2}=\pi.
\]

Its complete unbounded circuit enclosure is strictly positive and contains
independent rational Machin bounds for `pi`. All 46,128 cells and the full
tail are included; the requested width is eight and the attained width is

\[
\frac{26041018395082427607885780256499660}
     {5192296858534827628530496329220096}<8.
\]

The absolute exterior tail is one at upper cutoff `1358954496`.
Deleting the Fourier phase gives a strictly negative interval and fails the
independent integral. The full endpoints are in `local-checks.json`.

```sh
python explore/circuit-general/bulk-fourier-api/verify_local.py
```

## Exact controls

The read-only verifier computes the Fourier Gaussian from the grounded vertex
inverse, in a different spanning-tree cycle basis, and compares it with the
new cycle-space interval algorithm. Its ordinary off-diagonal covariance is
computed from the original grounded response; it does not reuse the circuit
inverse, interval cofactors or Wick implementation.

| Control | Coverage |
|---|---:|
| Original graphs | 16 |
| Loop orders | 1 through 5 |
| Holomorphic dimensions | 0, 1, 2 |
| Real dimensions | 1, 2, 3 |
| Complete exact density evaluations | 72 |
| Original marked cofactors checked against the grounded answer | 250 |
| Removed-contact mutations detected | 22 |
| Separate global-polynomial comparisons | 8 |
| Independent exact points enclosed in original time boxes | 24 |
| Nonzero complete higher-loop boundaries, with two integral enclosures each | 2 |

The 72 evaluations include two unrelated rational time assignments per graph,
all original source vertices, repeated second currents and mixed third words.
The grounded reference checks all omitted-edge cofactors by its exterior form;
the new evaluator is compared on every mark through two loops and on both
endpoint marks at the higher orders. The non-series-parallel graphs include
the subdivided tetrahedron, the bipartite four-loop core, and its admissible
five-loop two-edge attachment. There are nonzero one-, two- and three-real-
direction finite-density controls. No zero-local-kernel substitution is used
for a finite heat boundary.

Two additional complete integrations enclose the same original boundary
separately by the new circuit route and the old global-polynomial route.
They include all seven faces of the non-series-parallel three-loop
tetrahedron subdivision, and all seven faces of a two-loop graph with two
real directions and a repeated original current. Both integrated values
are certified strictly negative. The complete rational endpoints, original
sources and current slots are recorded in `checks.json`.

For the original oriented bigon, both faces are independently integrated by

\[
-4\int_{1/2}^{1}e^{-(2-u^2)}\,du
\]

at cutoffs `(2,14)`. Alternating Taylor polynomials give exact rational bounds
on this primitive. Every complete mesh enclosure contains both bounds. The
width returned for the requested `1/100` is exactly

\[
\frac{9353734084840491}{1152921504606846976}<\frac1{100},
\]

using 512 cells. Keeping only one of the two faces fails this comparison.
Forcing all three global-polynomial budgets to one still reproduces the
complete integral through the circuit fallback.

The unbounded upper boundary is compared with the separate primitive having
lower endpoint zero. The new geometric mesh obtains

\[
-\frac{258256656350730013165212553}{309485009821345068724781056}
\ \le\ \mathrm i^{-1}K_{\varepsilon=2,L=\infty}
\ \le\
-\frac{113353695756353840607457}{151115727451828646838272}.
\]

Its width is less than `1/8`. It uses 1,152 cells, finite cutoff
`137438953472`, and the rigorous absolute exterior tail `1/64`. Every
constant comes from the original all-sector bound; the analytic primitive
is used only for the independent comparison.

## Scope and reproducibility

The [proof](PROOF.md) establishes finite-step rational enclosure at any
positive requested width, absent an explicitly imposed resource limit, for
every connected admissible positive-loop graph through five loops with at least one real
direction and exact rational sources. The existing admissibility checker
exhausts all necessary chain subsets at loop order at most five. The proof
also covers every finite original holomorphic-current word and the unbounded
upper heat faces.

This closes an implementation restriction in the unified evaluator. It does
not produce new finite zeta expressions, a defect evaluator, or a generic
efficient bound on the number of cells. The earlier purely holomorphic
zero-momentum polynomial and scalar-period budgets are unchanged. The A5
full-mark gate therefore remains open; this work supports bounded partial
credit for the additional complete domain.

```bash
python code/tests/test_bulk_fourier_boundary.py
python explore/circuit-general/bulk-fourier-api/verify.py
python code/tests/test_bulk_momentum.py
python code/tests/test_bulk_kernels.py
```

The first two commands verify the new controls without rewriting receipts.
`verify.py --write` regenerates the complete rational record in `checks.json`.
The latter commands check compatibility with the existing momentum and bulk
dispatchers. The calculation uses Python and the repository's existing
optional scientific dependencies. It uses no external service, approximate
reconstruction, or unrecorded period data.
