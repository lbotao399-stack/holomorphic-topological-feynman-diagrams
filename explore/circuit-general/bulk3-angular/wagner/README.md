# Seven propagators between two integrated points and three anchors

The first evaluation here is the [bare Wagner graph at historical index 320](320.json).
With the original edge order and the three unit sources at vertices 8, 9,
10 and their negative sum at 11, the result is
$$
-\frac{5471142973169}{1396768665600000}
+\frac{233549486749}{11316412800000}\zeta(3)
+\frac{859349}{28576800}\zeta(5)
+\frac{221}{436590}\zeta(3)^2
-\frac{553}{10560}\zeta(7).
$$
For arbitrary balanced sources on these sites multiply by the fifth
power of the determinant of the first three. The argument evaluates
the complete bare numerator. The identities below require neither
a basis conjecture for periods nor a relation between different
zeta values. The elimination succeeds on the certified input. The
choice of pivots need not work for arbitrary powers or current words.

For 400 stars with sources on the arms the [reflection rule](obstruction.md)
moves a pole from the triangle perimeter to the exterior tree polynomial.
The [independent certificates](../../../../notes/reviews/2026-12-13-obstruction.md)
prove positive pole orders on both sides for the complete signed inputs.

[Original scalar generation](scalar.py) · [Reduction](blocks.py) ·
[Terminal integrals](terminal.py) · [Endpoint proof](endpoint_ext.md) ·
[Assembly](calculate.py) · [Independent checks](../../../../notes/reviews/2026-12-13-wagner-bare.md)

The [second calculation](cascade.md) evaluates the 12-edge chart
at index [337](337.json) with an additional divergence in the
isolated variable. Both charts admit [optional multiplication in
squared distances](symmetric.md) via `--fast`.

The same method with a different integration graph determines [253 and 261](pair.md), including an all-order reflection identity on the original currents.

The [backward spectator equations](inverse.md) resolve [266](266.json). Four more two-star values at [275](275.json), [276](276.json), [277](277.json) and [278](278.json) have only rational, cubic and quintic entries. The [replay](../../../../notes/reviews/2026-12-13-double-star.md) gives the original-label tests and the two exact current moments at 278.

The [termwise choice of anchors](partition.md) and the earlier single placement give eight further Wagner values. They yield the [sharp fixed six-slot theorem](fixed_slots.md) on all four families.

The [extended table](more.md) completes all eight double-star V8_2 inputs and gives 20 further Wagner values plus signed reductions at 366, 361 and 362. The [signed method](signed.md) handles a negative paired power in graph 401.

## Position integral and four anchors

[Graph 398](double.md#graph-398) uses the streamed four-anchor reduction.
The [independent integration](../../../../notes/reviews/2026-12-13-wagner-stream.md)
also checks the original determinant on two inverse charts.

[Graph 392](double.md#graph-392) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-392.json).

[Graph 354](double.md#graph-354) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-354.json).

[Graph 405](double.md#graph-405) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-405.json).

[Graph 396](double.md#graph-396) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-396.json).

[Graph 368](double.md#graph-368) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-368.json).

[Graph 383](double.md#graph-383) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-383.json).

[Graph 357](double.md#graph-357) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-357.json).

[Graph 322](double.md#graph-322) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-322.json).

[Graph 400](double.md#graph-400) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-400.json).

[Graph 335](double.md#graph-335) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-335.json).

[Graph 330](double.md#graph-330) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-330.json).

[Graph 375](double.md#graph-375) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-375.json).

[Graph 370](double.md#graph-370) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-370.json).

[Graph 334](double.md#graph-334) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-334.json).

[Graph 336](double.md#graph-336) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-336.json).

[Graph 378](double.md#graph-378) has an [independent terminal and Euler check](../../../../notes/reviews/2026-12-13-wagner-stream-378.json).

Start with the [signed current minor and resistance changes](../README.md).
Suppress the four marked vertices, replace the two unmarked stars
at 0 and 4 by private triangles, and merge the parallel pair.
The resulting 6,377 scalar terms have common denominator 14,400. With
Schwinger powers $\alpha_e$ the position powers are $p_e=8-\alpha_e$.
Their sum is 40. Use the measure $d^{16}x/\pi^8$ and the factor
$\prod_e\Gamma(p_e)/\Gamma(8)$ on the **original** tuple only. This
converts the scalar integral to the position integral with two
positions pinned to zero and a unit vector. All subsequent identities
work with the unweighted position measure.

Take the three finite anchors at vertices $1,3,6$ and complete the graph
by a fourth anchor at infinity. At each finite vertex the missing
power to infinity is 16 minus the sum of its original incident
powers. This makes every incident sum 16, including that at infinity
since $6\cdot16-2\cdot40=16$. For the linked pair $X,Y$ at vertices
$2,7$ denote the power between them by $h$ and their four lists of
anchor powers by $a,b$. The isolated vertex 5 has four anchor powers
$c$. Write $d_{ij}$ for the powers between anchors, in lexicographic
order on the four slots $0,1,2,3$. These slot indices in the argument
below are distinct from the original vertex numbers. Every term obeys
$$
 \sum_i a_i=\sum_i b_i=16-h,\quad \sum_i c_i=16,\quad
 a_i+b_i+c_i+\sum_{j\ne i}d_{ij}=16 .
$$

Each non-omitted edge of power $p$ gives the factor
$|x-y|^{-2p}$. An edge to infinity gives the factor one. The completed
position integral is unchanged by choosing any three anchors for zero,
the unit vector and infinity. Changing the finite pins first amounts
to integrating the common scale over one unit of log length. Indeed,
choose the largest pairwise distance of the finite vertices between
1 and $\exp(1)$, quotient translations by fixing one vertex at zero,
and pass to polar coordinates for any second vertex. The scale measure
is $dr/r$ since the sum of powers is 40. At fixed shape its interval
has log length one. The angular factor for the second vertex is
$2/\Gamma(8)$ for every choice. Translation changes the choice of
origin by a linear map of absolute determinant one. Inversion about
zero exchanges zero and infinity. Its volume factor $|x|^{-32}$ and
the factors from
$|x'-y'|^2=|x-y|^2/(|x|^2|y|^2)$ give precisely the completed powers.
These changes generate the required permutations with no multiplicative
constant.

### Strict cuts including negative powers

For a subset of $k$ completed vertices require its internal sum of
powers to be strictly below $8(k-1)$ when $2\le k\le5$. By the
incident sums a subset and its complement have identical margins.
Only pairs and triples need checking. The pair condition is that
every edge power is below eight. For triples the remaining tests are
$$
 a_i+b_i+h<16,\qquad
 d_{ij}+\max(a_i+a_j,b_i+b_j,c_i+c_j)<16.
$$
Triples containing $X$ and the isolated vertex or $Y$ and the isolated
vertex follow from the pair bounds when they contain one anchor.
The three unpinned vertices have internal sum $h$. Three anchors
have complementary internal sum $a_l+b_l+c_l+h<24$ at the remaining
anchor $l$.

These inequalities suffice even with negative powers. Stereographic
compactification of every integrated point absorbs the volume factors
by the incident sums. The remaining integrand is a product of powers
of chordal distances on a compact sphere. In a small collision cluster
at most one pinned point can occur. Order the lengths of a minimum
spanning tree of that cluster. Each pair distance is between the largest
edge length along its tree path and six times that length. Thus both
signs of exponents admit uniform bounds in each such sector. Root the
tree at the pin if present, or at any free vertex otherwise. Integrating
relative displacements along tree edges gives the radial measure
$r^{16}dr/r$ per edge up to bounded angular factors. For an initial
segment of the ordered edges, each nontrivial component with $k$
vertices contributes radial exponent $16(k-1)$ minus twice its internal
power sum. The total exponent on each successive ratio is positive.
This proves absolute convergence by a finite cover and justifies
termwise use of the retained period relations.

## The two-variable integration by parts

Write $I(a,b,c,d,h)$ for the completed position integral and
$e_i$ for a unit shift on one anchor, $e_{ij}$ for a unit shift of a
pair power. Choose anchor $j$ at infinity and write $A_i$ for the
position of finite anchor $i$. With all other positions fixed integrate
the divergence in $X$ of $X-Y$ times the integrand. Use
$$
 2(X-Y)\cdot(X-A_i)=|X-Y|^2+|X-A_i|^2-|Y-A_i|^2 .
$$
The constant term is $16-2h-\sum_{i\ne j}a_i=a_j-h$.
Restoring the omitted charges gives the identity
$$
\begin{aligned}
0={}&(a_j-h)I(a,b,c,d,h)\\
 &+\sum_{i\ne j}a_i I(a+e_i-e_j,b-e_i+e_j,c,d,h)\\
 &-\sum_{i\ne j}a_i I(a+e_i,b+e_j,c,d-e_{ij},h-1).
\end{aligned}
$$
The decrease in $d_{ij}$ is required to balance the two increased
charges when $h$ drops. It is invisible in the derivation with $j$
at infinity. At a fixed finite anchor the flux vanishes with a bound
by a constant times $r^{15-2a_i}$. At $Y$ the bound is $r^{16-2h}$.
At infinity the bound is $r^{2a_j-16}$. Each has the required sign by
the pair tests. Terms with zero coefficient are omitted before checking
the shifts. The remaining terms pass the strict cuts. Thus the identity
can be integrated over all other variables. The swapped identity
interchanges $a$ and $b$.

### Elimination and the exceptional unit power

Fix $h$, $n_i=a_i+b_i$ and $d$. Then $c$ is determined. The first two
lines of the identity stay in this finite system. To assemble all rows,
enumerate integer $a_i,b_i\le7$ with the displayed sums and keep the
signs of the interior sector. In one sector all entries are positive.
In another there is one negative entry, moved to $a_0$ by permutation.
Any zero entry is a boundary. Every row tests its start and each
shifted tuple against the exterior powers. In particular the limit
for a pair power $d_{ij}$ is $15-\max(a_i+a_j,b_i+b_j)$ on unchanged
terms and one larger on a term that decreases that pair power. The
isolated vertex constraint is preserved by a decrease. For the other
triple condition, increasing $n_i$ by one occurs only with a drop
in $h$. Pair bounds are checked before any increase. The shifted
tuples automatically conserve the seven incident sums.

The signed input is a linear combination over each such system. Sparse
elimination subtracts a combination of its integral identities from that
input. [The program](blocks.py) checks the rational combination in the
**original rows** on every interior coordinate, retaining all boundary
coefficients. At 320 the blocks visited in descending order are

| $h$ | Systems | Systems with residual terms |
|---:|---:|---:|
| 5 | 161 | 0 |
| 4 | 687 | 0 |
| 3 | 1,576 | 0 |
| 2 | 2,952 | 0 |
| 1 | 5,103 | 1,192 |

For a remaining unit-power block choose a pair $i,j$ and include the
auxiliary $h=2$ rows with sums $n-e_i-e_j$ and direct powers $d+e_{ij}$.
Their lower-power shifts land in up to six unit-power systems,
including the desired one. Include the ordinary rows of the required
unit-power systems in the same solve. Boundary starts at $h=2$ are
allowed since their coefficients are known on the terminal side.
The auxiliary system must itself pass the exterior cuts. The
[order list](order.json) proposes a pair and assigns a stage to
each sorted tuple. A shifted unit-power term outside the active system
is accepted only at an earlier stage or on a boundary. The code checks
the descent and can try the other pairs. A prime selects a candidate
minor, then rational elimination and multiplication on **all**
coordinates certify the identity. None of the stage hints or modular
ranks is used as evidence that an identity holds. At 320 the 2,798
initial residual terms require 1,837 successful auxiliary solves after
grouping and propagation. The final collection contains 509,009
nonzero terms. Every one passes the full balance and strict tests.

## Terminal evaluation

[The evaluator](terminal.py) uses three cases.

* At $h=0$ the integrals at $X,Y$ and the isolated vertex are independent
  one-loop triangles on the four anchors. Multiply their exact
  [one-loop expressions](../../three-stars/star.py) by the direct anchor
  factors in the common variables $A=|z|^2$, $B=|z-e|^2$ for the free
  anchor $z$ and unit pin $e$. This accounts for 282,145 terms.
* There are 1,912 terms with a common empty anchor slot $a_i=b_i=0$.
  Send the other three anchors to the fixed positions. The $X,Y$ pair
  and the remaining two integrated points are independent two-point
  integrals.
* In the other 224,952 terms, exchange $X,Y$ as needed and choose
  $a_i=0$, $b_i>0$. Leave this anchor at $z$. Integrating $X$ gives
  a triangle at $Y$, multiplied by the direct powers on $Y$. Integrating
  the isolated vertex gives a second triangle at $z$, with the direct
  anchor powers. The sole remaining link has power $b_i$. This is
  exactly the [two-endpoint problem](endpoint_ext.md). A rational
  endpoint at $z$ can instead be integrated first as a triangle after
  placing two of its positive powers at the finite pins.

A triangle with completed powers $(u,v,w,f)$ summing to 16 and one
nonpositive power is rational. Move that power to infinity. The
evaluator checks the triangle is a Laurent polynomial in $A,B$.
To restore an original nonpositive $u$, invert at zero and use
$A^{-w}$ times the exchanged triangle at $1/A,B/A$. For $v$ use the
reflected formula. For $w$ invert at the free anchor and rescale the
fixed separation to one. This gives $A^{8-u-w}B^{8-v-w}$ times the
triangle $(u,v,f,w)$ at $B,A$. Every monomial used in a new endpoint
integral is checked against the endpoint bounds.

For a two-point pair write its charges to the three pins as $a,b$
and its connecting power as $h$. With pin $r$ at infinity add
the harmless unit edge of power $a_r+b_r+h-8$ between the other
pins. The six finite powers now sum to 24. If all lie in $1,\ldots,7$,
the [wheel formula](../../cores/wheel.py) for $K_4$ with Schwinger
powers $8-p$ supplies the position integral after multiplication by
$\Gamma(8)/\prod\Gamma(p)$. Otherwise integrate a rational triangle
first, leaving the elementary two-point coefficient
$$
 \frac{\Gamma(8-u)\Gamma(8-v)\Gamma(u+v-8)}
 {\Gamma(u)\Gamma(v)\Gamma(16-u-v)}
$$
for each resulting pair $u,v<8$ with $u+v>8$. The program requires
one of these convergent routes to succeed.

## Normalization and reproduction

The two-point products retain the original $1/\Gamma(8)$. The plane
parts use the angular factor
$-\Gamma(8)(z-\bar z)^{14}/14!$ against $d^2z/\pi$, cancelling this
divisor. After collecting the endpoint weights there are 223,832
nonzero inputs to the endpoint identities. They give 20,897 plane
rows, including 185 contacts. There are 4,363 further rows from
triangle products. The [complex boundary calculation](../../zigzag-angular/integration.md)
evaluates the whole sum with a common cutoff. Add the separate
two-point coefficients to obtain the displayed result. The
[independent calculation](../../../../notes/reviews/2026-12-13-wagner-bare.md)
uses real Euler integration for both planes and a separate treatment
of all 1,912 two-point products.

From this directory, with Python, NetworkX and python-flint, run

~~~sh
python3 -B scalar.py /tmp/htf-v84 320
python3 -B calculate.py /tmp/htf-v84/320.scalar.json | cmp - 320.json
~~~

The default archive is the directory containing the scalar input.
The options `--stop reduced` and `--stop prepared` end after the rational
identities and after the endpoint inputs respectively. Resume with
`--resume reduced` or `--resume prepared` on matching archives.
`HTF_ENDPOINT_CACHE` may point to a cache directory for the choice
of endpoint minors. The rational solves and full comparisons still run.
