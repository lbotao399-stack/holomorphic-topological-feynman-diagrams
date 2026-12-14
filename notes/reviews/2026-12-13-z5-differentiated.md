# Checking twelve integrated derivatives on the original networks

[Independent replay](2026-12-13-z5-differentiated.py) ·
[Exact data](2026-12-13-z5-differentiated.json) ·
[Quadratic responses](../../explore/circuit-general/bulk3-angular/z5_quadratic.md)

Use graphs 82, 90, 96 and 127 in the original unit frame.
The marked label 15 is a middle segment of a three-edge chain.
Write $t$ for its resistance, $U$ for the tree-complement polynomial
and $\rho$ for the current on this edge driven by its own unit dipole.
For balanced injections $S,T$ write the grounded electrical solutions
as $Y_i(S),Y_i(T)$, and put
$$
 E=\sum_i t_iY_i(S)Y_i(T),\qquad H=U E.
$$
The check uses the original signed volume and these electrical
solutions throughout the inverse charts.

Vary $t$ alone at fixed injections. The two terms differentiating
the currents in $E$ vanish because the differentiated solution has
zero divergence while the resistance times the other solution is
a potential gradient. Thus $E'=Y_{15}(S)Y_{15}(T)$. Also
$tU'/U=1-\rho$ by the edge omission formula.
The integrated derivative uses weight $t^4/U^8$ in ordinary $dt$
at fixed other resistances. In fact $E$ is bounded on this half-line
by routing on a fixed tree missing edge 15 and polarizing the energy.
The boundary term vanishes since $U$ is positive affine with positive
slope. The two-forest expansion and strict sector margins in the
[calculation](../../explore/circuit-general/bulk3-angular/z5_squares.py)
control the remaining variables.

Integration by parts gives the multiplier $(4-8\rho) E/t$ in place
of $E'$. Take one ninth of this new multiplier plus eight ninths
of the initial one. Pointwise, the resulting multiplier is
$$
 \frac{8Y_{15}(S)Y_{15}(T)+(4-8\rho)E/t}{9}
 =\frac{8H'-4H/t}{9U}.
$$
The left side gives the inverse-chart calculation. The right side
explains the two signs in the forest algorithm. A complement
containing edge 15 contributes $4/9$ and one missing it contributes
$-4/9$, both after division by $tU$.

## Exact integration in the inverse charts

Apply the [signed share coordinates](2026-12-13-path-bare.md)
at each of two rational assignments of the ten terminal resistances.
There are two intervals for singly subdivided edges, one triangle
for the marked chain and two parallel intervals after both stars.

* On either singly subdivided edge the bare degree bound is four.
  A two-forest complement can contain **both** segments. The resulting
  degree bound is six, so the rule uses the seven nodes $j/8$,
  $1\le j\le7$, with weights from the exact moment equations.
* On the marked chain the bare density supplies the fourth power
  of the middle fraction. A two-forest can omit at most two of
  the three segments, since otherwise the two interior vertices
  would already give two isolated components. Division by the
  middle resistance leaves a polynomial of degree at most five.
  Use the thirteen-node [simplex rule](2026-12-13-z5-first.md).
* On a parallel pair the signed determinant has degree at most
  two in the conductance fraction $u$. In all four graphs the
  marked chain is separate from both merges. The responses on
  its middle edge are independent of the parallel fraction.
  After distributing injections to the ends of each chain, the
  summed energy is the reduced energy plus the energies of the
  chains with both ends grounded. This follows by writing the
  solution on each chain as the harmonic interpolation of its
  endpoint potentials plus the zero-boundary solution, whose
  cross term vanishes by summation by parts. The reduced energy
  is independent of $u$. A chain correction is linear in its
  total resistance at fixed series shares, hence can only add
  a simple pole at a vanishing conductance fraction.

For the last assertion the possible pole cancels. Any merged chain
carrying an injection contains only one bivalent source. When its
conductance fraction is zero the current along it lies in the
one-dimensional span of that source, since the current of the
reduced link is zero. Every derivative tangent to the face is
still in that span. The normal derivative adds at most one dimension.
But a divergence-free variation on a nonbridge edge can have any
of three components by varying one cycle. Therefore the full
signed determinant vanishes on that face. Its polynomial factor
cancels the pole. This proves sufficiency of the five-node interval
rule on the two parallel shares.

There are $2\cdot7^2\cdot13\cdot5^2=31850$ grounded solves per
graph, each used for all three coefficients. The two evaluations
test each full scalar polynomial. Each term also passes every
one of the 22 strict cyclic cuts of the terminal. The
[first-current Mellin tests](2026-12-13-z5-first.md) apply
unchanged at level nine. The independent real Euler evaluation
checks the full angular polynomials at orders $-5$ through zero,
with all negative coefficients zero and the finite parts agreeing
in every channel. This covers all twelve rows, in addition to the
[separate level-ten check](2026-12-13-z5-square.md) at 82.

Use the common parent directory of the four production archives.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-z5-differentiated.py \
  "$archive" | cmp - 2026-12-13-z5-differentiated.json
~~~
