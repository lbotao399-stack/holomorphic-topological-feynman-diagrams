# Review of the five-loop bound on $\mathbb C^2$

The [complete graph argument](../../explore/circuit-general/zigzag-angular/earlier.md),
[dual calculation](../../explore/circuit-general/zigzag-angular/dual.md) and
[degree argument](../../explore/circuit-general/zigzag-angular/higher.md)
give a uniform upper bound for all finite holomorphic current insertions
on the original admissible graphs through five loops on $\mathbb C^2$.
The three scalar families V7_0, V7_2 and V7_3 each have the **exact**
rational span
$$
 1,\quad\zeta(3),\quad\zeta(5),\quad\zeta(3)^2,\quad\zeta(7)
$$
at **every** allowed integer level. Here exact span means equality
between the two rational spans as spaces of real numbers. No numerical
independence assumption is used.

## Three separate lower bounds

I checked the ordered [level-three scalar tables](../../explore/circuit-general/fiveloop/tables)
against the digests of the [independent scalar integrations](2026-12-13-v7.md).
For each set of five rows below, I checked strict convergence on all
2,046 nonempty proper edge subsets and expanded the coefficient
determinant as 120 signed products, in the column order above.

| Family | Zero-based row indices | Minimum convergence margin | Determinant |
|---|---|---:|---:|
| V7_0 | 0, 1, 2, 3, 6 | 1 | $77875/1728$ |
| V7_2 | 0, 1, 2, 3, 4 | 1 | $175/36$ |
| V7_3 | 0, 1, 2, 3, 4 | 1 | $-245/9$ |

For a scalar period $I_q$ with edge powers $\alpha$, write $b_\tau$
for the indicator vector of the complement of a spanning tree $\tau$.
Inserting the sum of tree-complement monomials in both numerator
and denominator gives
$$
 I_q(\alpha)=\sum_\tau I_{q+1}(\alpha+b_\tau).
$$
Each summand converges by positive domination. Its total power is
$5(q+1)$ and every index remains strictly between zero and $q+1$.
Thus the three nonsingular matrices prove the three lower bounds
for all $q\ge3$. Smaller positive levels are impossible since eleven
positive indices must sum to $5q$. The individual scalar statements
do not claim sharpness for every fixed physical source or inserted word.

## Independent enumeration

The [review program](verify_20261213_five_loop_bound.py) starts from
one edge. At each step it either joins a new vertex to two old ones,
or replaces an edge by two edges through the new vertex and joins it
to a third old vertex. It identifies isomorphic outputs at each order.
Neither the graph atlas nor the historical labels enter generation.

For completeness, a sparse graph on $v$ vertices with $2v-3$ edges has
minimum degree at least two for $v>2$ and average degree below four.
Deleting a degree-two vertex inverts the first step. For degree three
delete the vertex and consider adding an edge between two neighbors.
A pair is blocked exactly when a set containing them already saturates
the bound $2s-3$ on its $s$ vertices. This includes an existing edge.
No such tight set contains all three neighbors, since adjoining the
deleted vertex would violate sparsity. If all three pairs were blocked,
choose one tight set for each. Two intersecting in at least two
vertices have tight union, by adding edge counts and using sparsity of
the intersection. This is impossible. The three pairwise intersections
therefore consist of one distinct neighbor each. Adding the three edge
counts now gives $2s-3$ on their union of size $s$, again impossible.
This proves that the second step can be inverted as required.

I checked all subset bounds, all orders of suppressing degree-two
vertices with parallel edges coalesced, and the sums of orbit sizes.
Every five-loop output matches a unique historical graph and its scalar
family. This includes graph 50 independently of the historical source
specialization. The 88 graphs account for 193,953 labelled graphs.

## All current positions before any edge is eliminated

At the conductances $1,2,\ldots,N$ in lexicographic edge order, let
$B$ be the grounded incidence matrix, $C$ the diagonal matrix of
conductances and $R=CB^{\mathsf T}(BCB^{\mathsf T})^{-1}$. The columns
of $R$ describe unit injections at each ungrounded vertex, with the
opposite injection at ground. For resistance $t_j$,
$$
 \partial_{\log t_j}R_{ei}
 =((RB)_{ej}-\delta_{ej})R_{ji}.
$$
I compared these entries against independent inversion of every
nonsingular tree incidence matrix. Tree currents are averaged with
weights equal to the products of the conductances in each tree.
Their covariance with $b_{\tau j}$ reproduces the displayed derivative.
Testing the entire source basis covers each balanced source by linearity
at this conductance point. The checks use 12,816 trees, 5,310 current
entries and 56,766 resistance derivatives across 88 graphs.

For every graph the matrix with rows $(1,b_\tau)$ has rank $N$. On
each of 150,264 nonempty proper edge subsets the minimum omitted count
equals the cycle rank, and a larger count occurs. The arbitrary-order argument
uses the [determinant identity](../../explore/circuit-general/twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals).
A contributing minor requires $N$ affinely independent indicators.
They cannot all attain the minimum on any of those subsets. Appending
any $m$ insertion trees adds at least $m$ times the cycle rank on
that subset, preserving the strict margin at level $N+m$. This
argument keeps repeated insertions, both source components and all
eliminated edges. The empty word is included. The single edge at
zero loops has no integration variable.

## Checks on the weight arguments

**Series and parallel reductions.** The two beta changes preserve
positive integrability. A parallel merge retains a positive exponent
because the two-edge subset has cycle rank one, and the terminal
banana is treated separately. In both tetrahedron gluings, completing a
piece with position decay $(r^2)^{-s_j}$ requires a *Schwinger* index
$s_j$ on the terminal edge. The two pieces have $s_1+s_2=q$ in the
shared case and $q+\alpha_{56}$ in the linked case. In the second
case the remaining position exponents are $s_2,q-\alpha_{56}$. The
two-point gamma factors leave exactly
$\Gamma(q)\Gamma(\alpha_{56})/(\Gamma(s_1)\Gamma(s_2))$. The planar
prism inversion uses the original Schwinger indices as the dual
position powers. The bipartite graph has three actual stars and no
fictitious gamma factor between the fixed hubs. These reductions and
the earlier wheel bounds give the required inclusion for all the
other entries in the [census](../../explore/circuit-general/zigzag-angular/earlier.json).

**Planar duals.** Both proposed slot orders identify complementary
spanning trees. Inverting the resistances replaces each index
$\alpha_e$ by $q-\alpha_e$, leaving the original $\alpha_e$ in
position space. For the convolution step let $w=z-b$ with $b=\bar z$,
$D=\partial_z\partial_b$ and $T=(\partial_z-\partial_b)/w$.
Direct differentiation gives $[D,T]=T^2$ and $D-T=w^{-1}Dw$.
With $\lambda=q-1$ this implies
$$
 (D-\lambda T)T^h(\Phi/w)
  =T^h((D\Phi)/w)-(\lambda-h-1)T^{h+1}(\Phi/w).
$$
The last term vanishes at $h=\lambda-1$. For a path exponent
$q-m$ the longest primitive required in either variable has order
$m+\lambda-1$. The formula for that primitive is the binomial
expansion of the kernel $(z-u)^{m+\lambda-2}/(m+\lambda-2)!$
in the integration variable $u$. Thus an entire edge introduces at
most two word letters regardless of its index. The successive
harmonic corrections have possible singular divisors
$(t+1)(t+1-\lambda-l)$, where $l$ is the harmonic degree.
The bound $t+1\le m-1<\lambda$ excludes resonance. For the $j$th
potential, the near-hub estimate $O(r^{-2q+2j+\epsilon})$ at distance
$r$ gives $o(r^{-2\lambda})$ since $j\ge1$ and $\epsilon>0$.
This excludes even the lowest singular harmonic, which local
integrability alone would allow. Decay at infinity determines the
polynomial part. Hence the corrections introduce no new
constants. The last angular factor $w^{2\lambda}$ cancels even
the largest diagonal pole $w^{-(2\lambda-1)}$. Three path
convolutions and one final primitive give at most seven letters.

**Path with two triangles.** I expanded the angular polynomial in
powers of the Taylor variable at each integer pole difference.
Keeping its constant term for poles with equal partial-fraction
orders gives canceling pairs by interchange. For the other terms the
two powers after clearing the diagonal are
$s-r+u,s-p+q-2-u$, using the notation of the
[degree proof](../../explore/circuit-general/zigzag-angular/higher.md).
The constant Taylor term has the additional binomial support
restriction. This places both powers inside the required interval
for a leading-weight term, and at least one for the next weight.
The independent integer check includes every ordered path and
triangle power tuple at $2\le q\le9$ before grouping equal pole lists.
There were 31,998 admissible path inputs and 1,086 admissible triangle
inputs. The grouped checks cover 904,971 leading and 2,102,820
next-weight monomials counted with their multiplicities in the test.

For V7_3 write $R=4q-7$ for the diagonal exponent. The symmetric
highest numerator has separate degrees at most $R-2$, so it has a
rational primitive with no logarithm. The odd letters $F,K$ vanish
to positive radial degree at all three punctures. Terms from that
primitive retaining all eight letters therefore have zero boundary.
After differentiation the only homogeneous degree capable of
giving an ordinary double simple pole has $i+j=R-2$. Evaluating the
primitive of $x^i y^j/(x-y)^R$ at $x=0$ gives
$$
 -\frac{1}{y}\sum_{u=0}^i
       \frac{(-1)^{u-R+1}}{R-1-u}\binom iu
 =\frac{(-1)^{R+i}}{y}\frac{i!\,j!}{(R-1)!}.
$$
The equality follows by the beta integral with exponents $j,i$.
This value is antisymmetric since $R$ is odd. The symmetric
coefficients cancel it. For an original weight-seven term,
$i+j=R-2$ forces *both* powers into the allowed interval once one
lies there. This excludes both the double simple poles and the
exceptional logarithmic tangential step at that weight. At lower
weight the [diagonal reduction](../../explore/circuit-general/zigzag-angular/diagonal.md)
can leave weight unchanged in the exceptional step and then requires
at most one ordinary letter. Consequently the final bound is seven.

## Replay and assessment

The three upstream programs reproduced their receipts byte for byte.
The [additional receipt](2026-12-13-five-loop-bound.json) uses
NetworkX, python-flint and the independent review program above.
The commands below run from the repository root.

~~~sh
python -B notes/reviews/verify_20261213_five_loop_bound.py | diff - notes/reviews/2026-12-13-five-loop-bound.json
cd explore/circuit-general/zigzag-angular
SV_WMAX=7 python -B check_higher.py | diff - higher.json
SV_WMAX=7 python -B check_dual.py | diff - dual.json
SV_WMAX=7 python -B earlier.py | diff - earlier.json
~~~

I recommend one **$1/16$ increment under A2** for the sharp
arbitrary-level scalar span on the three seven-vertex cores together
with the resulting uniform bound for arbitrary original-current
insertions on $\mathbb C^2$ through five loops. This extends to
every convergent integer index vector and all balanced rational
sources. The historical evaluations, the zigzag sharpness result,
the lower-level reference tables and the new checks receive no
additional credit here. The remaining three-dimensional bulk
polynomials and current tensors are outside this result.
