# Original-circuit enclosure theorem

Use the graph, cycle, source, current and orientation conventions of
[`code/htk/CONVENTIONS.md`](../../../code/htk/CONVENTIONS.md), and the
Fourier mean and phase of the preceding
[complete heat-boundary calculation](../bulk-fourier/README.md).
There are `n` loops, `H` holomorphic directions, `T>=1` real directions,
and `N=(H+T)n+1` ordered original edges. Sources and real Fourier momenta
are balanced rational vectors. The inserted word is any finite list of
original holomorphic-current slots, with repetitions retained.

## 1. Finite expressions without a global numerator

The original resistance matrix, Kirchhoff polynomial and particular tree
current are the repository's `M`, `U` and `tree_flow` output. For every
holomorphic or real source direction the exact electrical current is

\[
y=y^{\mathrm{tree}}
-C^{\mathsf T}M^{-1}Ct\,y^{\mathrm{tree}},
\qquad M=CtC^{\mathsf T},\qquad U=\det M.
\tag{1}
\]

Indeed the particular tree current has the required divergence, every cycle
has zero divergence, and multiplying (1) by `Ct` gives zero. These two
equations characterize the original current uniquely at positive times.
Every original edge and source row occurs before the loop solve. The
implementation uses the same positively oriented cycle basis throughout.

Changing the particular tree does not change (1). On each interval cell the
algorithm chooses a spanning tree ordered by the midpoint resistances. This
reduces cancellation in distant cells; it changes neither the current nor
its source. A fixed finite graph has only finitely many possible choices.

For a real block, take the coefficient of its original `n`-edge differential
monomial. It is its cycle minor times the complete Wick sum on those edges.
After removing the common phase `i^(nT)`, each unpaired edge has its real
mean current and each pair of distinct edges has coefficient

\[
\frac12(C^{\mathsf T}M^{-1}C)_{ef}.
\tag{2}
\]

There is no diagonal pair because distinct exterior slots have distinct edge
labels. The recursive Wick sum includes every partial matching, not only
complete pairs or only means. A holomorphic block has the cycle minor times
the product of its original currents. Wedge the `T` real blocks before the
`H` holomorphic blocks, keeping the original edge-order shuffle signs.
For omitted edge `e`, divide its cofactor by `(-1)^e t_e` and by
`U^(H+T/2)`, then multiply by the original current word and `exp(-P)`.
This is precisely the full Fourier density in the preceding calculation.

The algorithm evaluates these finite expressions directly. It never needs
their common expanded resistance polynomial. The largest matrix that needs
an inverse is the `n`-by-`n` matrix `M`; the holomorphic determinant does
not require inversion. Enumeration of minors and Wick matchings is finite.
For `n<=5` no inverse matrix exceeds size five. The elementary graph
admissibility check is the existing complete chain-subset check: at most
twelve nontrivial chains occur through five loops.

## 2. Rational interval extension

Fix a positive compact original time box. The exact values of `U` at its
two coordinatewise corners enclose `U` everywhere on the box: the
spanning-tree formula is a positive sum of cotree monomials. Its lower
endpoint is strictly positive.

Every entry of `M` is a rational linear expression in the times. Enclose
its inverse through its adjugate and the preceding positive enclosure of
`U`. Cofactor determinants are bounded by interval expansion and by the
row-multilinearity estimate already used in `htk.forest_cubes`. If a matrix
has midpoint entries and interval radii, the determinant differs from its
exact midpoint determinant by at most

\[
\prod_{\mathrm{rows}}
  \left(\sum_{\mathrm{columns}}|\text{midpoint entry}|
       +\sum_{\mathrm{columns}}\text{radius}\right)
-\prod_{\mathrm{rows}}
  \sum_{\mathrm{columns}}|\text{midpoint entry}|.
\tag{3}
\]

This follows by expanding multilinearly in the rows, retaining every term
with at least one perturbation row, and bounding a determinant by the product
of its row sums. It requires no nonzero midpoint determinant or pivot.
The bound tends to zero as the box diameter tends to zero. The same argument
bounds the holomorphic determinant even at a zero of that determinant.

Interval arithmetic applied to (1), (2), every Wick matching and every
exterior partition consequently encloses the entire density coefficient.
The exponent `P` is the minimum of the electrical energy at fixed original
divergence. Increasing a resistance increases that energy for every admissible
current, hence increases its minimum. The two coordinatewise corner values
therefore also enclose `P`.

Dyadic square-root bounds enclose the remaining factor `U^(-1/2)` for odd
`T`. Alternating exponential bounds, with exact scaling and repeated squaring,
enclose `exp(-P)`. These are the previously established rational routines in
`htk.bulk_momentum`; their arithmetic precision increases during refinement.
All endpoints, products, sums, outward roundings and integrations are rational.

For any fixed positive box, the inverse denominator is bounded away from
zero. Every arithmetic operation above is then uniformly continuous.
Equation (3) also converges at singular current determinants. The finite
number of possible particular trees gives a common convergence modulus even
when the midpoint ordering changes. Thus the widths of these density
enclosures tend uniformly to zero as the mesh size tends to zero and the
transcendental arithmetic precision tends to infinity.

## 3. Every finite heat face and a prescribed error

The original form is horizontal and its omitted-edge cofactor is
`(-1)^e t_e D`. On the face `t_e=epsilon`, the boundary orientation cancels
that sign and leaves the integral of `epsilon D` over all other original
times in `[epsilon,L]`. Distinct marked faces meet only in measure-zero
sets. The implementation visits each of the `N` marked faces and every cell
of its full `(N-1)`-dimensional mesh.

Multiplying the lower and upper density bounds by the cell's positive exact
volume and by `epsilon`, and summing all cells and faces, gives rational
lower and upper bounds for the original integral. Uniform refinement has
maximum diameter tending to zero. The total face volume is fixed, so the
uniform density-width bound makes the total integral width tend to zero.
Increasing arithmetic precision controls its error on that same total volume.

The optional geometric mesh first partitions each positive time axis into
the exact intervals `[epsilon,2epsilon]`, `[2epsilon,4epsilon]` and so on,
ending exactly at `L`. There are finitely many such intervals at fixed `L`.
Each interval is subdivided into `2^level` equal rational pieces. Their
Cartesian products still cover every original face exactly, with each cell's
own volume. The same compactness argument proves convergence.

It follows that, for every positive rational requested width, `enclose`
terminates after a finite refinement level when no user resource limit is
imposed. A declared cell or level limit is checked before accepting a result;
exceeding it raises an exception and never changes the integral's scope.

## 4. Infinite upper cutoff with every insertion factor

The preceding heat-boundary proof already supplies the original all-sector
majorant. Its constants are recorded explicitly here because the new
evaluator uses them without constructing a numerator.

At normalized resistances, every holomorphic current in coordinate `a` is
bounded in absolute value by the sum of the absolute non-root sources in
that coordinate. This is the original positive spanning-tree current
identity. Multiply `n` such bounds in each of the `H` holomorphic blocks,
and one further bound for **each** supplied current slot. Repeated slots
give repeated factors; no derivative order disappears from the tail.

For a real current, `t_e |w_e|^2 <= P`. For a covariance entry, the positive
matrix inequality `M >= t_e C_e C_e^T` and Cauchy--Schwarz give

\[
|(C^{\mathsf T}M^{-1}C)_{ef}|
\le (t_e t_f)^{-1/2}.
\tag{4}
\]

For a term containing `j` real means, the scaling factor
`r^(j/2) exp(-rP)` times their product is bounded by
`ceil(j/2)!` times the product of the associated inverse square roots.
One may replace that factorial by `ceil(nT/2)!` in every term. Dropping the
pair factors `1/2` only enlarges the bound.

There are exactly

\[
\frac{(N-1)!}{(n!)^{H+T}}
\tag{5}
\]

ordered partitions of a marked face's edge slots into the ordered blocks.
The number of partial matchings on `n` real slots is the finite recurrence
with initial values one at zero and one slots and with next value equal
to the previous value plus `(n-1)` times the value two steps earlier.
Raise this number to power `T` for all real directions.

In each of the `N!` ordered time sectors the original admissibility inequality
gives a successive-ratio exponent plus one at least `1/2`, as proved in the
preceding heat-boundary calculation. All holomorphic minors and real edge
slots are retained in that bound. On the portion with maximum time larger
than `L`, the product of those ratios is less than `epsilon/L`; hence

\[
\int_{\prod x<\varepsilon/L}\prod x^{-1/2}\,dx
\le 4^{N-1}(\varepsilon/L)^{1/4}.
\tag{6}
\]

Multiply (6) by `N!`, (5), the partial-matching count to power `T`,
`ceil(nT/2)!`, all `nH` source factors and every inserted-current factor.
This is the evaluator's complete tail constant. It is independent of the
Fourier momenta because their powers were absorbed by their own exponential
energy. The implemented factor is the reciprocal of
`floor((L/epsilon)^(1/4))`, computed by two exact integer square roots.
It is a rational upper bound for `(epsilon/L)^(1/4)`.

For a requested width, `enclose` chooses an integer scale at least eight
times the tail constant divided by that width and fixes
`L=epsilon*scale^4`. The resulting two-sided tail width is at most one
quarter of the requested width. It then applies Section 3 to this **fixed**
compact domain. Finite-step termination follows, and adding the symmetric
tail interval gives the requested enclosure of every unbounded heat face.
An expanding domain with an uncontrolled expanding mesh is not used.

## 5. Independent arithmetic and integration checks

`verify.py` forms the ordinary real covariance from the grounded vertex
response, uses a different cycle tree, constructs the full original exterior
Gaussian, and compares exact rational coefficients, radical factors and
energies. It checks every contact and every original source before integration.
The complete receipt covers the original graphs and counts in `README.md`.

The finite and unbounded bigon primitives are integrated independently by
Taylor polynomials with exact rational endpoint bounds. They check the
orientation, Fourier phase, exponential, full marked-face sum, finite mesh
refinement, infinite tail and requested error. A removed face fails; removing
the Gaussian contacts changes twenty-two exact higher-loop controls.

These checks supplement the finite-expression and convergence proofs. They
are not an extrapolation from finite loop order. Their purpose is to test
the original normalization and implementation independently.

## 6. The original local kernel with one real direction

Set the real momenta to zero and take `T=1` and positive even `n`. The real
means and `P` are identically zero. Every surviving real Wick term contains
exactly `n/2` covariance pairs. Under `t -> r t`, each pair has degree minus
one, every holomorphic current has degree zero, and `U` has degree `n`.
The omitted-edge cofactor is divided by its original time. Consequently
the complete scalar density, including any finite repeated current word,
has degree

\[
-\frac n2-n\left(H+\frac12\right)-1
=-\bigl((H+1)n+1\bigr)=-N.
\tag{7}
\]

The original oriented projective form has degree `N-1`. Its density of
degree `-N` multiplies the Euler-contracted volume, whose scaling degree
is `N`; their product is unchanged by positive rescaling. Each positive
ray has a unique representative with minimum time one, except that ties
lie on face boundaries of measure zero. The complete union of the `N`
faces `t_e=1`, with every other time in `[1,infinity)`, therefore integrates
exactly the original projective local form. The convergence and full
infinite tail are those proved in Section 4. There is no limiting Taylor
truncation, restriction of source momenta, or discarded insertion.

`ExactLocalFourierKernel` uses precisely this boundary. The underlying
Fourier object returns the real coefficient of `i^n`; the original local
kernel is that coefficient multiplied by

\[
i^n=(-1)^{n/2}.
\tag{8}
\]

When this sign is negative the wrapper negates and exchanges the interval
endpoints. The absolute tail is unchanged. All returned local receipts
have phase zero, so they bound the original real local kernel itself.
The constructor imposes no global-numerator or cell budget.

For efficiency its interval calculation may use the omitted cofactor
belonging to the largest midpoint time. Section 3's horizontality identity
is an exact identity at every positive time: each signed cofactor divided
by its own time is the same scalar density. Thus every choice encloses
the same function on the entire cell. The original integration face,
its orientation and its complete domain are unchanged. There are only
`N` possible cofactor choices, so the compact uniform-convergence argument
in Section 2 applies to all of them simultaneously.

For every positive rational width, `enclose` terminates by Sections 3 and
4 and applies (8). `interval(level)` requests width `2^(-level)`; an
explicit upper cutoff instead exposes the original mesh refinement with
the complete exterior tail. The optional `terms` method intersects the
successive rational enclosures, takes their midpoints and telescopes the
midpoint differences. Its exact remainder bound is half the width of the
intersection and tends to zero. The resulting infinite rational series
therefore has the original local kernel as its sum.
