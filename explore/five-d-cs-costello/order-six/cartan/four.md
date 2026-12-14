# Four-loop Cartan terms by direct differentiation

The [table](four.json) computes the four-loop part of both tests in
[the three-point identity](README.md#two-coefficients-per-even-order)
at orders four through six. It uses the original 50 four-point graphs,
all external permutations, the bare vertex set, every single symmetric
vertex and all 2,750 quadratic placements. The two entries at each
order in `four_loop` are the cyclic and double tests. At order five
the odd coupling $bN$ is divided out. The variable `pi2` means $\pi^2$.
Subtracting from the theta residual gives the six-loop entries in
`six_loop_without_unknowns`. The double entry is complete. In the
single entry add $6(c_2 N^2+c_4 N^4+c_6 N^6)$, as in (2).

## The derivative in the original chart

Use the original order $H,X_0,X_1,X_2$. By the [soft-leg sign
calculation](README.md#proof-by-one-soft-external-leg) the required
quantity is **minus** the derivative at $p_H=\delta v$, adjusting
$p_2$ by $-\delta v$. Use the original
[four-loop chart](../quadratic/README.md#two-insertions-without-a-quartic-interpolation-grid)
with nine total path resistances and four simplex coordinates. On
each core edge $e$ the vertical columns of the two holomorphic row
blocks are
$$
   C_e\otimes(p_{a_1}+\cdots+p_{a_j}),\qquad 1\le j\le l_e,
$$
up to the already extracted path lengths, where $a_1,\ldots,a_{l_e}$
are its successive original marks. Subtract the preceding column
starting from the last. This unimodular operation leaves the four
individual columns $C_e\otimes p_{a_j}$, one of them zero at
$\delta=0$. Hence no derivative of any other factor contributes.
Put $C_e\otimes v$ in this single column and evaluate all currents,
all vertex determinants and all other vertical columns at the
stationary sources. In particular, a decoration on the $H$ vertex
vanishes. This argument also covers several marks on the same edge.

For each choice of the slot of $H$, fix the remaining three momenta
in increasing slot order to $(1,0),(0,1),(-1,-1)$. A permutation of
these three is a unimodular map with determinant its sign. Pulling
the velocities back to this chart replaces $v$ by the momentum
in the slot occupied by $X_0$ for the cyclic test, or by minus
the momentum in the slot of $X_1$ for the double test. The fourth
power of the determinant from the two holomorphic blocks is one.
The vertex powers give the sign of the three-slot permutation
raised to the number of marks with repetition. Multiply this by
the ordinary four-slot alternation and the minus derivative sign.
The velocity is linear, so two coordinate velocities suffice at
each $H$ slot.

In the trace tensors only the cyclic word $H X_0 X_1 X_2$ and the
pair of words $(H X_0)(X_1 X_2)$ respectively survive. Their
values on the indicated test matrices are both one. In particular
the reversed cyclic word is not a second contribution. The
[quadratic colors](../census/four_loop_quadratic_colors.json)
include the internal scalar term between symmetric vertices.
For a single symmetric vertex the code computes the color directly
with the same cyclic orders. For lower degrees the unused slots in
the two-factor algorithm receive a constant unit determinant in
the otherwise unused $H$ position. The physical value of a mark
at $H$ remains zero and is discarded before this padding.

## Integration and tests

The [replay](four.py) uses the same $3^8$ interpolation, simplex
moments, overflow checks and period evaluators as the
[original calculation](../quadratic/README.md). Padding by a unit
determinant contributes its numerator $U$ and denominator $U$ in
this chart. Hence every order uses pole $15/2$ and integral powers
summing to 30. No new scalar family is needed. Every mode has a
separate check at resistances $(2,3,5,7,11,13,17,19,23)$ using
the undifferentiated chart. For the bare polynomial $P(\delta)$
use
$$
 12P'(0)=P(-2)-8P(-1)+8P(1)-P(2).
$$
This is exact since each exterior minor of the source transforms
linearly under this rank-one perturbation and the bare degree in
such minors is four. The test then applies the marked polynomial
at zero. The [independent verification](../../../../notes/reviews/2026-12-13-cartan-four.md)
instead varies the full marked integrand on two graph representatives.

The completed replay checks 4,564 modes and sums 7,662,088 weighted
scalar orbits, counted with multiplicity across requests.
The fields in each graph row are detector, insertion type, rank
exponent, number of weighted scalar orbits and two rational
coefficients in $1,\pi^2$. The original automorphism divisor and
heat factor $\pi^{-2}$ have been included. Apply factors $1,1$,
$-(10+3N^2)/20$ and $-N^2/4$ to `bare`, `one`, `square` and `pair`
respectively. At orders four and five the sums agree identically
with the required polynomials after theta subtraction.

As a separate normalization check, in the top rank the product of
the nine disk exponentials is $e^{bz}$ since signed areas sum to
one. In particular the cyclic leading coefficients at orders four
and five in our convention both equal $T_4(1)$. The order-six
coefficient is
$$
 -\frac18 T_4(1)-\frac1{40}T_4(S_2).
$$
Here $b^2=-1/4$ and the stripped coefficient $A_2=-1/40$.
The code checks both independent [order-four](../planar/triangle/periods.md)
and [decorated disk](../planar/triangle/periods2.md) integrals.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B four.py | cmp - four.json
~~~

An optional `--scratch DIRECTORY` keeps each completed graph between
runs. Use a fresh directory to reproduce all integrations from scratch.
