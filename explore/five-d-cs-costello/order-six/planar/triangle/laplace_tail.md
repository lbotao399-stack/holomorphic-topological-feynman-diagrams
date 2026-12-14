# A sharp integrated exponent for the planar Hermite series

In the [odd-degree expansion](hermite.md#formula) take absolute values
**inside** each wedge integral, sum the terms with some
$q_{ij}\ge 2^N$, and average over independent uniform positions.
For any even order $h\ge2$ and $N\ge1$ the result is bounded by
$$
 \frac{B_h\,2^{-5N/2}}{1-2^{-5/2}}.
$$
Here $B_h$ is finite, independent of all positive offsets and given
by a finite graph sum below. In particular one can use
$$
 B_2=32/3,\quad B_4=\frac{3208907728517615772137}{21474836480000},
 \qquad B_6=\frac{646821722195250175526338516667}{169869312000000}.
$$
Thus $N=29$ suffices at order six for absolute error below $10^{-6}$
in the integrated mean, before division by $46080$. This is an
analytic error estimate. Computing the finite remainder directly at
that cutoff would still be prohibitive. The [leading constant](leading_tail.md)
exists and is strictly positive at every even order. The
[Dirichlet moment bound](gamma_rows.md) provides a complementary
estimate on individual multiplicities.

## Absolute variation without counting nonlinear roots

Keep the notation $T,G,q,d_i,P_{ij},a_q,r_i,\mathcal C_T(Y)$ of
the expansion. Write $s_i$ for the number of neighbors of $i$ in
the support $G$, and $\lambda_{ij}=q_{ij}/d_i$. For one row allow
all nonnegative weights on those neighbors which can be completed
by nonnegative weights on the three corners to a probability
distribution of mean $Y_i$. This is a compact convex polytope
cut out by the three barycentric inequalities. The true row is
admissible by equilibrium, assigning unused weights by barycentric
coordinates. The positive offset gives strict slack in every
inequality for interior $Y_i$.

Write $M_i$ for the maximum of $r_i$ on this polytope and $P^*$
for a maximizing row. All supported entries there are positive,
since sufficiently small positive weights are feasible. We claim
$$
 \int_{\mathcal C_T(Y)}|dr_1\wedge\cdots\wedge dr_h|
 \le \prod_i M_i\,\prod_i
 \begin{cases}1&s_i=1,\\2s_i&s_i>1.\end{cases}                 \tag{1}
$$
Indeed take the directional derivative of $\log r_i$ from the
maximum toward any admissible row. Dropping the row index, this
gives $\sum_j z_j\le1$ for $z_j=\lambda_j P_j/P_j^*$.
Append $z_0=1-\sum_j z_j$ with $\lambda_0=0$. The inequality is
strict on true rows, which lie in the interior. With $A=d_i/2$,
$$
 F=r_i/M_i=\prod_{j\ne0}(z_j/\lambda_j)^{A\lambda_j},
 \qquad dF=F\sum_{j\text{ including }0} A(\lambda_j-z_j)d\log z_j .
$$
For $s_i>1$ and fixed $z_j=x$, weighted arithmetic and geometric
means on the other entries give
$$
 F\le g_j(x)=
 (x/\lambda_j)^{A\lambda_j}
 ((1-x)/(1-\lambda_j))^{A(1-\lambda_j)} .
$$
Use one for the factor of exponent zero. The absolute coefficient
of $dz_j$ is at most $(1-x)|g_j'(x)|$. The integral of this
bound on $(0,1)$ is at most $1+(1-\lambda_j)$, splitting the
rise and fall about $\lambda_j$ where $g_j=1$. For the slack
entry only the fall occurs and the integral is at most one.
These costs sum to at most $2s_i$. If $s_i=1$, use
$F=z_1^A$ directly with cost one.

Expand the wedge by choosing one coordinate from each row.
Every chosen coordinate, including slack, is a ratio of affine
functions of the lengths with positive denominator. At fixed
values the equations are affine in the $h$ coordinates of the
equilibrium cone. At a regular preimage their coefficient matrix
is nonsingular, by multiplying each derivative by its denominator.
Consequently there is at most one regular preimage. Apply change
of variables on the regular locus for each choice, extending its
image to the unit cube. The singular locus contributes zero to
that term. The product of the one-dimensional bounds gives (1).

## A linear loss in the graph Laplacian

Place the equilateral triangle in the unit disk with its corners
on the circle. This affine change preserves barycentric constraints
and the uniform law. For $|u|\le1$ the function
$$
 y\longmapsto f(y)e^{u\cdot y},\qquad f(y)=(1-|y|)e^{|y|}
$$
is concave on the disk. In fact at radius $r$ the radial derivative
of $\log f$ is $-r/(1-r)$ and the negative logarithmic Hessian has
radial and transverse entries $(1-r)^{-2},(1-r)^{-1}$. Write
$u_r$ and $u_t$ for the radial and transverse parts of $u$, with
$u_r$ signed. The squared gradient of the tilted logarithm in the
inverse of this positive matrix satisfies
$$
 ((1-r)u_r-r)^2+(1-r)|u_t|^2
 \le 1-r(1-r)(1+u_r)^2\le1 .
$$
This is exactly the Hessian test after exponentiation, by
Cauchy–Schwarz. At the center the matrix extends as the identity,
and continuity gives concavity up to the circle.

Let $L$ have diagonal $d_i$ and off-diagonal $-q_{ij}$.
Take $u_i=-(LY)_i/|(LY)_i|$ when the denominator is nonzero,
and zero otherwise. Apply concavity to each independently
maximized row completed by its corner weights. Since $f$ vanishes
at the corners,
$$
 \sum_j P^*_{ij}\frac{f(Y_j)}{f(Y_i)}
                  e^{u_i\cdot(Y_j-Y_i)}\le1 .
$$
Take weighted log means with weights $\lambda_{ij}$ after dividing
each summand by its weight. Multiply by $d_i$ and sum. Symmetry of
$q$ cancels the logarithms of $f$ exactly, leaving
$$
 \sum_{ij} q_{ij}\log(\lambda_{ij}/P^*_{ij})
 \ge \sum_i |(LY)_i| ,
$$
with ordered pairs on the left. In particular, with $e$ the
number of undirected support edges,
$$
 a_q\prod_i M_i\le
 (4/3)^h(2/5)^e
 \prod_{ij\in G}q_{ij}^{-1/2}\prod_i d_i^{-1/2}
 \exp\left(-\tfrac12\sum_i |(LY)_i|\right).                    \tag{2}
$$
For the constants, $\sqrt d(d-2)!!(\exp(1)/d)^{d/2}$ starts at
$\sqrt{\exp(1)}$ for $d=1$. Its ratio at step two is
$\exp(1)(d/(d+2))^{(d+1)/2}\le1$ by the logarithm series.
Use $\sqrt{2\exp(1)/\pi}<4/3$. The [factorial estimate](hermite.md#two-convergence-estimates)
there gives $n!\ge\exp(11/12)\sqrt n(n/\exp(1))^n$ by telescoping.
The Taylor polynomial through degree six gives $\exp(11/12)>5/2$.
Substitution of $\lambda$ cancels the remaining powers and
exponentials since $\sum_i d_i=2\sum_{ij\in G}q_{ij}$.

## Integrating every component

For each connected component with $n$ vertices let $\tau$ be
the sum over spanning trees of the products of their edge
multiplicities. Fix one root position and change the remaining
positions to $z_i=(LY)_i$. The Jacobian is $\tau^2$ by the
incidence determinant expansion, once per spatial direction.
The omitted $z$ is minus the sum of the others. Extend the
nonroot integrations to the plane. For $p(z)=e^{-|z|/2}$ the
resulting integral is the $n$-fold convolution at zero,
$$
 p^{*n}(0)=\frac1{(2\pi)^2}\int_{\mathbb R^2}
 \left(\frac{8\pi}{(1+4|\xi|^2)^{3/2}}\right)^n d^2\xi
 =\frac{(8\pi)^{n-1}}{3n-2}.
$$
Indeed integrate the radial variable first in the Fourier
transform of $e^{-a|z|}/|z|$ for $a>0$. The angular integral of
$(a+\mathrm i|\xi|\cos\theta)^{-1}$ is $2\pi/\sqrt{a^2+|\xi|^2}$
by symmetry and the tangent substitution on a quadrant.
Differentiate in $a$, negate and set $a=1/2$ to obtain the
displayed transform. It is integrable. Including the uniform
density $4/(3\sqrt3)$ at the nonroots and averaging the root,
the cost of this component is at most
$$
 \frac{20^{n-1}}{(3n-2)\tau^2},\qquad
 \frac{32\pi}{3\sqrt3}<20 .                                   \tag{3}
$$

## Summing all levels, including ties

Give each edge level $\lfloor\log_2 q_{ij}\rfloor$. Let $K$ be
the maximum level, and $H_j$ the set of edges at level at least
$j$, for $1\le j\le K$. For a nonempty edge set $H$ write
$v(H),c(H)$ for the numbers of vertices and components after
discarding isolates and $\rho(H)=v(H)-c(H)$. A spanning forest
chosen in decreasing level order uses exactly $\rho(H_j)$
edges of $H_j$ at every step, since its restriction is maximal
there. Its single term in the product of the tree sums gives
$\prod\tau\ge 2^{\sum_j\rho(H_j)}$.

An edge at level $k$ has $2^k$ possible multiplicities, each
contributing at most $2^{-k/2}$ in the edge factor of (2).
Use the largest incident level in the vertex factor.
Together with (3), the power of two per level is $2^{-w(H_j)/2}$,
where
$$
 w(H)=5v(H)-|H|-4c(H).
$$
A single edge gives five. All other nonempty sets give at least
eight by additivity over components and the planar bound of
$3v-6$ edges for one component with $v\ge3$ vertices.

Factor out $2^{-5K/2}$ and set $R(H)=2^{(5-w(H))/2}$. For
a nonempty edge set $M$, let $U(M)=1$ on single edges and otherwise
define recursively
$$
 U(M)=\max\left(1,
 \frac{\sum_{\varnothing\ne H\subsetneq M}R(H)U(H)}
 {1-R(M)}\right).
$$
For every fixed length, the sum of products of $R$ over all
weakly decreasing chains of nonempty subsets starting inside $M$
is at most $U(M)$. This holds for the empty chain. For the next
length split according to the first set, bounding the term of
equality by $R(M)U(M)$ and using the recursion for the rest.
On one edge all weights are one and there is just one chain.

At the first level $H=H_1$ the low edges carry exactly one.
The parities on the high edges are independent fair bits in each
bin. Relative to all edges odd, the vertices requiring a parity
flip are those with even $s_i$. They must occur in even numbers
in each component of $H$, **including** isolated vertices.
When this holds the admissible fraction is $2^{-\rho(H)}$,
otherwise zero. Indeed, freely choose the bits off a spanning
forest, then leaf elimination determines all remaining bits and
leaves just the component conditions. At vertices outside $H$ we
also have $d_i=s_i$ exactly.

Thus a valid $B_h$ is obtained by summing over the labelled disks
and all supports $G$ meeting every vertex, multiplying (1)'s row
costs and the constants
$$
 (4/3)^h(2/5)^{|G|}
 \prod_{\text{components of }G}\frac{20^{n-1}}{3n-2}
$$
by the sum
$$
 \sum_{\substack{\varnothing\ne H\subseteq G\\
                   \text{component conditions}}}
 R(H)U(H)2^{-\rho(H)}
 \prod_{i\text{ outside }H}s_i^{-1/2}.
$$
For an odd-sized component of $G$ the handshake identity already
excludes every term. The $K$-th bin is bounded by $B_h2^{-5K/2}$.
Summing in $K$ proves the claim without any polynomial loss.

## Sharpness and replay

For two positions let $q=2j+1$ with $j\ge1$. The [exact
two-position formula](hermite.md#all-integrated-coefficients-at-two-positions)
gives a lower bound on the absolute contribution by taking the
absolute value after summing the disks,
$$
 \frac{2}{\pi q}\frac{\binom{2j}{j}}{4^j}
 \mathbb E(k_u k_v)^{q/2}.
$$
The probability that both admissible fractions exceed $1-1/q$
is $1/(2q-1)^2$ by the joint tail formula. There the power is
at least $(1-1/q)^q\ge1/4$ by monotonicity for $q\ge2$.
The binomial ratio is at least $1/(2\sqrt j)$ by induction,
since $(2j+1)^2\ge4j(j+1)$. Thus each odd multiplicity contributes
at least $q^{-7/2}/(16\pi)$. Summing the $2^{N-1}$ odd numbers
in $[2^N,2^{N+1})$ proves the matching lower exponent.

The [calculation](laplace_tail.py) enumerates the [disks](tri.py)
once before the $h!$ label assignments, reusing all subgraph
calculations. It rounds each square root, continuation bound and
first-level summand upwards on the grid $2^{-48}\mathbb Z$.
For example the integer numerator for $1/\sqrt m$ is
$1+\lfloor\sqrt{\lfloor(2^{96}-1)/m\rfloor}\rfloor$.
Increasing $R$ also decreases the positive denominator in the
recursion. The remaining operations are rational. The
[receipt](laplace_tail.json) uses $1-2^{-5/2}>3/4$ and a squared
integer comparison for the reported cutoffs.

~~~sh
python3 -B laplace_tail.py | cmp - laplace_tail.json
~~~

An [independent replay](../../../../../notes/reviews/2026-12-13-laplace-tail.py) uses the full
binary span of the endpoint vectors. Its cardinality gives the
parity denominator, and a pair belongs to that span exactly
when its endpoints are connected. It reconstructs all support
counts, continuation constants and thresholds from the same disks.

~~~sh
python3 -B ../../../../../notes/reviews/2026-12-13-laplace-tail.py | cmp - laplace_tail.json
~~~
