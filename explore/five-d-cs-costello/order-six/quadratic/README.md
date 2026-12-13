# Quadratic vertex insertions in the sixth-order cubic

## Physical scope

At formal order six a geometric four-loop contact has either one
order-two vertex or two distinct order-one vertices. The
[fifty original graphs](../../../../deepen/o3/higher_orders/four-loop-graphs.json)
therefore give

\[
50\cdot 10=500,\qquad 50\binom{10}{2}=2250
\]

placements, including the 165 previously solved by
[series and parallel reduction](../series-parallel/README.md).
The calculation below keeps both kinds separately on each original graph.
It evaluates the finite determining input of the
[manuscript](../../../../notes/5d-cs-all-orders/sections/all_orders.tex),
\[
(X_0,X_1,X_2,X_3)=(E_{12},E_{23},E_{34},E_{41}),\qquad
(p_0,p_1,p_2,p_3)=((1,0),(0,1),(1,1),(-2,-2)).
\]
The matrices are the indicated matrix units at rank at least four.
The six-loop scalar contribution on this same input remains open.
Arbitrary external four-cochains are outside this calculation.

## Entire four-loop contribution

The following table gives the detector on all fifty four-loop graphs,
divided by \((\epsilon\pi\nu)^3\) before the determining divisor 64.

| Power of \(N\) | Rational coefficient | Coefficient of \(\pi^2\) |
|---:|---:|---:|
| 0 | \(\frac{36828466122887}{882882000000}\) | \(- \frac{2998089548227}{711659520000}\) |
| 2 | \(\frac{204042649088269903}{1170219960000000}\) | \(- \frac{1979226221434157}{112086374400000}\) |
| 4 | \(\frac{1057946752766566007}{77234517360000000}\) | \(- \frac{92144962524607}{66421555200000}\) |
| 6 | \(\frac{4780923923022557}{24715045555200000}\) | \(- \frac{511885186009}{26085556224000}\) |

The [exact assembly](assembly.json) records 2,124
independent direct-fibre comparisons, 10,217,910
nonzero labelled resistance coefficients, and 2,847,874
weighted scalar orbits summed across the separate graph and rank requests.
The primitive cores include 471 direct
worker comparisons. The [independent review](../../../../notes/reviews/2026-12-13-quadratic-review.md)
checks the physical colors, series-parallel regression, convergence,
planar identities and assembly.

## Two insertions without a quartic interpolation grid

Use the [original chain coordinates and orientation](../../../../deepen/o3/higher_orders/four_loop_reduction/README.md).
Each of nine core edges has resistance \(R_e\) and \(h_e\) inserted
bivalent vertices, with \(\sum_e h_e=4\). The four independent segment
fractions are coordinates on the product of the splitting simplices.
For the four-row cycle matrix \(C\), let
\(M=C\operatorname{diag}(R)C^{\mathsf T}\) and \(U=\det M\).

Before integrating the splitting fractions, the bare density has a factor
\(\prod_e R_e^{h_e}/(4U^{11/2})\). The remaining polynomial is quartic or
lower in the splitting fractions, homogeneous of degree nine in the
resistances, and of degree at most two in each separate resistance.
The original pole proof applies coefficient by coefficient because the
exterior cancellation precedes the splitting integration. Likewise, the
positive-infinity bound holds for every splitting point in the simplex
interior. A coefficient of a higher resistance power that vanished
throughout this open set would be the zero polynomial.

Thus the \(\binom{8}{4}=70\) splitting monomials can all be kept on one
\(3^8\) grid with \(R_8=1\) and the other eight resistances in
\(\{1,2,3\}\). The ninth exponent follows by homogeneity. The
[integer calculation](quadratic.cpp) cancels the chart denominator and
three extra powers of \(U\) at each node and checks every division. The
polynomial is integral by primitivity of the chart pivot and of \(U\).
No splitting average has been taken at this stage.

At any original vertex take the determinant of the first two incoming
holomorphic momenta in the [original local order](../../order-five/marked_inputs.py).
As in the [single-insertion proof](../../order-five/README.md), its product
with \(U\) is a determinant whose upper-left block is \(M\). The upper-right
block consists of the two cycle voltage sums of the affine particular
currents, and the lower blocks are the signed current readouts and local
offsets. Taking the Schur complement of \(M\) gives the asserted product.
Each resistance occurs as a single rank-one update in the four upper rows,
while the lower two rows are independent of the resistances. The product
is consequently homogeneous of degree four and separately affine in the
resistances, with splitting degree at most two.

More precisely, choosing any four resistance variables from the upper
rows factors out the determinant of the four chosen columns of \(C\).
Hence only cycle-matrix bases contribute. For each such basis, assign
one to its four resistances and zero elsewhere. Then \(U=1\) by
unimodularity and this evaluation isolates exactly that basis coefficient.
Although some resistances vanish, the inverse in this polynomial evaluation
exists. No integral is evaluated on a boundary.

The square or product of the resulting polynomials is formed **before**
the splitting integration. The combined numerator has degree seventeen
in the nine resistances with each separate exponent at most four. The
denominator has pole \(15/2\). For each chain, a monomial of splitting
exponents \(a_i\) integrates to
\[
\frac{\prod_i a_i!}{(h_e+\sum_i a_i)!}.
\]
The total splitting degree is at most eight, so the product of these
denominators divides \(12!\). This gives a single integer contraction of
the two seventy-entry arrays with normalization \(4\cdot12!\).
The build traps signed integer overflow. The C++ code encodes the first
eight resistance exponents in base five. The separate degree bounds rule
out carries.

## Colors, periods and normalization

The [physical color archive](../census/README.md) retains the scalar
inverse-pairing term also on an edge joining two odd vertices. For each
placement all 24 permutations of the external inputs enter with their
signs. A trace survives precisely for the cyclic word \((0,1,2,3)\).
Each assignment and its image under swapping sources zero and one have
opposite permutation signs. Their geometric factors are equal because
swapping the two holomorphic directions exchanges these two sources and
fixes the other two. The bare four-loop form acquires the fourth power of
the determinant and the two marks supply two more powers. Thus the
geometric multiplier is \((-1)^6=1\). Combining the signed colors in
each such pair preserves the full alternating answer.

For every nonempty source direction, decoration type and rank channel,
[calculate.py](calculate.py) checks the reconstructed numerator at
\(R=(2,3,5,7,11,13,17,19,23)\) against the direct rational inverse,
current determinants, Pfaffian and exact polynomial simplex integration.
The graph files store all these checks and the hashes of both the
individual numerator streams and the grouped scalar requests.

After including the chain Jacobian, each scalar exponent is its resistance
power plus \(h_e+1\). The sum is \(17+4+9=30=4\cdot15/2\).
Permutations preserving the full basis set preserve \(U\) and the
projective integral. The scalar requests group these orbits with the
original graph automorphism divisor included exactly once. Each retained
positive exponent vector is checked on all proper cyclic edge subsets
for strict convergence. In particular, adding a basis monomial increases
the sum of exponents on any subset by at least its cycle rank, since the
complement of the basis is a spanning tree.

Graphs 0–10 use the
[read-only scalar worker](../../../../code/htk/_bulk_period_worker.py).
For graphs 11–49 [primitive.py](primitive.py) batches the exact
[three-point formulas](../../../circuit-general/three-point-periods/README.md).
For the prism it orders the edges as the two triangles and the three
matching edges. For the bipartite core the three stars are the columns
of the three-by-three power array. The code clears denominators of each
star polynomial separately, convolves integer coefficients and groups
equal denominators of the terminal triangle moments. It checks the first,
middle and last scalar orbit of every nonempty request against the
separately classified worker. Both computations use the same analytic
three-point theorem.

The exact scalar channels are \(\pi^2\) and \(\pi^4\).
The files report their coefficients in that order. With the common
\(\pi^2\) removed the entries multiply \(1\) and \(\pi^2\).
The common four-loop heat factor is \((\epsilon\pi\nu)^2/\pi^2\).
After dividing the full detector by \((\epsilon\pi\nu)^3\), the square
channel consequently carries \(-(3N^2+10)/20\), and the distinct-pair
channel carries \(-N^2/4\). These are the original lower-order couplings.
[assemble.py](assemble.py) checks every graph and adds the result in two
ways, once from the complete trees and theta shapes and once from the
[earlier checkpoint](../current_checkpoint.json) with the previously
included three graphs subtracted. Both sums include the newly
integrated six-loop ladders. The determining divisor is 64.

## Two bare six-loop zeros on this input

[bare_detector.py](bare_detector.py) also applies the source swap directly
to the 4,373 nonzero six-loop colors. Here the bare determinant power is
six, so the same sign calculation holds. On graphs 1844 and 2030 every
cyclic trace coefficient is respectively \(-12N^2\) and \(12N^2\).
All double traces vanish on the chosen matrix units. Every paired
assignment therefore cancels before scalar integration.

A further zero applies to assignments placing the collinear sources
\((1,1)\) and \((-2,-2)\) on the same doubly subdivided core edge.
Both vertical splitting columns are the same cycle column tensored with
the respective cumulative charges. The charges are collinear and the
exterior product vanishes. This removes individual assignments without
eliminating additional complete graphs. The
[exact count](bare_detector.json) leaves 46,488 source directions on
4,371 bare six-loop graphs. The [independent graph review](../../../../notes/reviews/2026-12-13-six-loop-orbits.md)
further reduces the list by graph automorphisms. After the
[three six-loop ladders](../ladders/README.md) are integrated, 42,139
source representatives on 4,368 graphs remain for this input.
The full color census is unchanged.

## Replay

Use Python with NumPy, SymPy, python-flint, NetworkX and a C++17 compiler.
From the repository root the generation logs correspond to
[the series-parallel controls](controls.log),
[the doubled tetrahedron](calculate.log), and
[the two primitive cores](primitive.log).
The following default comparisons leave the stored coefficients unchanged.

```sh
python explore/five-d-cs-costello/order-six/quadratic/calculate.py --first 0 --last 2
python explore/five-d-cs-costello/order-six/quadratic/calculate.py --first 3 --last 10
python explore/five-d-cs-costello/order-six/quadratic/calculate.py --first 11 --last 38
python explore/five-d-cs-costello/order-six/quadratic/calculate.py --first 39 --last 49
python explore/five-d-cs-costello/order-six/quadratic/bare_detector.py
python explore/five-d-cs-costello/order-six/ladders/calculate.py
python explore/five-d-cs-costello/order-six/ladders/insertions.py
python explore/five-d-cs-costello/order-six/quadratic/assemble.py
```
