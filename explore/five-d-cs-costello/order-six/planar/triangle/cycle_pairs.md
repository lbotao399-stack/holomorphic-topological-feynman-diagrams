# All multiplicities on five-edge disconnected supports and the six-label path

A disconnected five-edge support in the sixth [Hermite mean](hermite.md)
has component sizes four and two. The four-label graph has four
edges, hence it is either a square or a triangle with a pendant
edge. Together these give $45+180=225$ placements. We use the signs
of the six-label contributions, with the original overall Hermite
minus included. The estimates below are **upper bounds** for the
sums, with no cutoff on any of the five multiplicities.

## One region for all tight choices

Fix generic positions $Y_i$ in the triangle and generic thresholds
$p_{ij}$ on all directed incidences. For each placement $m$, take
a pivot in the four-label component. By the [offset identity](offsets.md)
its signed count can be computed with just the pivot offset,
including insertions. Either all six labels are active or the
separate pair is inserted in a single face. In the latter case
the [two-label law](hermite.md#all-integrated-coefficients-at-two-positions)
gives at most one solution in that face with fixed combined sign.

Write $t_{ij}$ for lengths and $m_i$ for their incident totals.
Use the gauge $m_{\rm pivot}=1$. The pivot requires
$t_{ij}>p_{ij}m_i$ on all its support edges. Indeed under that
strict condition the minimum defining the pivot row is positive
and there is a unique rescaling to its prescribed offset. The
positive radial derivative preserves the sign. At every other
active label choose one tight neighbor $j$, with
$t_{ij}=p_{ij}m_i$. The other inequalities are strict. The separate
pair has a unique target in each direction even when inserted.

Use the [same active set and forest tests](hulls.md#one-possible-active-set).
The proof by a singular block applies once the tight choices are
fixed, because only one homogeneous scalar equation at each
nonpivot survives. Thus delete the strict interiors of separating
triangles missing the pivot in their strict interiors. At a
nonpivot active label, degree three would fix the barycentric
coefficients before imposing the tight threshold. Hence degree
at least four is necessary. For the pivot use every incident
active edge in turn as gauge. Each must allow a positive
[alternating forest](matching.md#an-alternating-determinant-and-its-surviving-forests)
with the pivot the unique active root and all active predecessors
active. These tests use only orientation signs.

There is a residual hull test **across different tight choices**.
At each nonpivot active label $i$, put
$$
 X_i=\frac{Y_i-\sum_{ij\in m}p_{ij}Y_j}
                  {1-\sum_{ij\in m}p_{ij}}.
$$
The sums here are over the support neighbors of $i$.
By the mean row this lies strictly inside the convex hull of the
active-disk neighbors excluding the chosen tight neighbor.
Indeed the residual weights are all strictly positive apart from
that single zero, and at least three noncollinear neighbors remain.
The point $X_i$ does not depend on which neighbor was tight.
Ignore this test at the pivot and at both labels of an inserted
pair. In all cases, including insertions, the mean row still gives
the necessary componentwise inequalities
$$
                       \sum_{ij\in m}p_{ij}Y_j\le Y_i .       \tag{1}
$$

Pack the surviving disk and tight-list candidates by the following
incompatibilities at fixed thresholds.

* Test weak separation of two residual hulls at the same label
  by any line through two of the nine points including corners.
  Strict interiors exclude simultaneous solutions.
* With identical tight lists apply the [expanded and active flip
  tests](hulls.md#three-incompatibilities), including the identical
  active disk test. All common scalar equations agree. The pivot
  and other strict inequalities cannot undo a sign exclusion.
* With identical active disks, two lists differing in exactly
  one active row cannot both give a positive contribution.
  Omitting that row leaves an affine line by regularity. On
  the segment joining the two solutions each of the two omitted
  linear forms is zero at its own endpoint and strictly positive
  at the other. Their derivatives along the line therefore have
  opposite signs. They fill the same slot in the determinant,
  and the pair insertion sign, if present, is fixed.

Start a class at a candidate of lowest remaining incompatibility
degree. Extend it with a candidate of lowest remaining degree
incompatible with every member, deleting each candidate immediately
upon use. Break ties by [expanded edge mask](hulls.md#three-incompatibilities),
then tight list as encoded below. Each class contributes at most
one positive solution. Take the least count $F_m$ over the four
pivots. This bounds the signed count at every generic threshold
list by offset invariance.

## A bound for the Dirichlet determinant

Use an integer $q\ge4$ and $p=q/(q-1)$, distinct from the individual
thresholds $p_{ij}$. On the four-label component write $n_e$ for
edge multiplicities and $d_i=\sum_{e\ni i}n_e$ for odd row degrees.
For row $i$ integrate $\prod_{ij\in m}d(p_{ij}^{n_{ij}/2})$ over (1)
and call the result $\Lambda_i$. Put $x_i=p d_i/2$. The [power
comparison](holder_rows.md#directed-threshold-integrals) bounds
the $p$th moment of $\prod_i\Lambda_i$ by
$$
 \mathbb E\det(I-P)^{-2}
 \prod_i\left(\frac{\prod_{e\ni i}\Gamma(1+n_e/2)}
                          {\Gamma(1+d_i/2)}\right)^p
           \frac{2}{(1+x_i)(2+x_i)}.                         \tag{2}
$$
Rows of $P$ are independent Dirichlet shares with parameters
$p n_{ij}/2$ and slack three.

The following determinant estimate works in any size for these
rows, with no self targets. Define
$$
 B(x)^2=\sum_{k\ge0}(k+1)
       \left[\frac{x(x+1)(x+2)}{(x+k)(x+k+1)(x+k+2)}\right]^2 .
$$
Then
$$
             \mathbb E\det(I-P)^{-2}\le\prod_i B(x_i),
              \qquad 1\le B(x)\le1+x/4.                     \tag{3}
$$
Indeed condition on the row totals $R_i$ and proportions. For
row totals below one, $\det(I-P)$ is positive by continuity along
$tP$, $0\le t\le1$, and the row norm bound. The determinant is
affine separately in every row. By convexity of the inverse square
we can upper bound by choosing a single outgoing neighbor per row,
with probability its proportion, sending the full row total there.
The totals are independent beta variables with parameters $(x_i,3)$
and are independent of these choices. For a deterministic selection
the determinant factors as $\prod_C(1-\prod_{i\in C}R_i)$ over
disjoint directed cycles, by permutation expansion. On each such
cycle take any two vertices $i,j$. Replacing the product by $R_i R_j$
increases the inverse square. Expand $(1-R_i R_j)^{-2}$ and apply
Cauchy–Schwarz to the beta moments, giving $B(x_i)B(x_j)$.
Vertices left out cost at most the extra factors $B(x)\ge1$.
Finally with independent $R,R'$ of identical parameters $(x,3)$
we have $(1-RR')^2\ge(1-R^2)(1-R'^2)$, giving
$$
 B(x)\le\mathbb E(1-R^2)^{-1}
 =\tfrac12\mathbb E\big((1-R)^{-1}+(1+R)^{-1}\big)\le1+x/4 .
$$

## Two trace formulas

Write $M=45$ or $180$, and let $S_q=\sum_m F_m^q$ over that
family. The independent two-label threshold factor summed over
its odd multiplicities is the [arcsine box](matching.md#averaging-the-target-boxes)
with mean $1/5$ and second moment below $61396825/10^9$. Its
$p$-norm is at most
$$
                   J_q=\left(5^{2-q}\frac{61396825}{10^9}\right)^{1/q}
$$
by Hölder between the first and second moments. Use Hölder over
positions and uniform placements with exponents $q,p$, and the
triangle inequality in the $p$-norm for the nonnegative four-label
majorants. Independence is used only between the pair factor and
the four-label threshold integrals. For either signed family sum $H$,
$$
           H\le M(\mathbb E S_q/M)^{1/q}\,J_q\,T.             \tag{4}
$$
Here $T$ sums bounds for the four-label norms including their
positive Hermite coefficients. All these arguments may first
be applied to finite sums. The following estimates prove
convergence of the majorants.

Define $W(d)=d^{-1}[2B(x)/((1+x)(2+x))]^{1/p}$ with $x=pd/2$.
Apply (2),(3), multiplying by
$(2/\pi)^2\prod_i(d_i-2)!!/\prod_e n_e!$. For one assignment
with $o$ odd edges the result simplifies to
$$
         (2/\pi)^{4-o}\prod_e \frac{(n_e!!)^2}{n_e!}
                         \prod_i W(d_i).                    \tag{5}
$$
Indeed $\Gamma(1+n/2)$ is $2^{-n/2} n!!$ times $\sqrt{\pi/2}$
for odd $n$, and just $2^{-n/2} n!!$ for even $n$.

Index the odd and even multiplicities by $i\ge1$ as $u_i=2i-1$
and $v_i=2i$. The respective edge factors in (5) are
$A_i=(2i-1)\binom{2i-2}{i-1}/4^{i-1}$ and
$D_i=4^i/\binom{2i}i$. Set
$$
 L_{ij}=\sqrt{A_i D_j}\,W(u_i+v_j),\qquad
 P(s)=\sum_{k\ge1} A_k W(u_k)W(s+u_k).
$$
Define $K^o_{ij}=\sqrt{A_iA_j}P(u_i+u_j)$ and
$K^e_{ij}=\sqrt{D_iD_j}P(v_i+v_j)$. The square alternates odd
and even, in two ways. In the triangle the two edges at the
pendant attachment have the same parity, the opposite edge the
other parity, and the pendant edge is odd. Hence summing (5)
gives
$$
 \begin{aligned}
 T_{\rm square}&=2(2/\pi)^2\operatorname{tr}[(LL^{\mathsf T})^2],\\
 T_{\rm triangle}&=(2/\pi)\operatorname{tr}(K^o LL^{\mathsf T})
       +(2/\pi)^2\operatorname{tr}(K^e L^{\mathsf T}L).       \tag{6}
 \end{aligned}
$$
These identities can equivalently be read as nonnegative
multiple sums with one index per edge.

## Bounding the infinite traces

The central coefficient $c_j=\binom{2j}j/4^j$ satisfies
$1/(2\sqrt j)\le c_j\le1/\sqrt{3j+1}$ for $j\ge1$ by induction
using $c_{j+1}/c_j=(2j+1)/(2j+2)$. The upper bound also holds at
zero. Consequently $A_i,D_i\le2\sqrt i$. From (3),
$2B(x)/((1+x)(2+x))\le2/x\le4/d$ and $W(d)\le4d^{-7/4}$.
Use $N=2^{64}$, $D=\sum_i A_i W(u_i)$ and
$\delta=64/\sqrt N$. The omitted part of $D$ for $i>N$ is at most
$32 N^{-1/4}$ by integrating $8t^{-5/4}$, since $u_i\ge i$.
The squares $L_{ij}^2$ are bounded by $32(i+j)^{-5/2}$.
For either $K$ use the same bound times $D^2$. Thus over entries
with at least one index beyond $N$ the sums of squares are bounded
by $\delta$ and $D^2\delta$, respectively, by summing over $i+j>N$.

Let $h$ and $k$ be upper bounds for the sums of squares in the
finite $N\times N$ sections of $L$ and the relevant $K$. For any
product of two or more matrices the absolute trace is bounded by
the product of their Frobenius norms, by repeated Cauchy–Schwarz.
To charge a missing summation index in (6), restrict the two
adjacent factors to their tails and leave the rest unrestricted.
For the square charge the four indices separately, costing at most
$4\delta(h+\delta)$ on the bare trace. For the triangle an index
joining two $L$ factors costs $\delta\sqrt{k+D^2\delta}$, and
each of the other two costs $D\delta\sqrt{h+\delta}$. These
bounds apply first on arbitrary finite sections and then by
monotone convergence.

The [program](cycle_pairs.py) bounds the finite sections in
359 blocks. Starting at $i=0$ take the next interval of indices
$i+1,\ldots,j$ with $j=i+1$ for $i<100$ and
$j=\min(N,i+\lfloor i/6\rfloor)$ afterwards. Keep the exact
first 100 edge factors, then bound the sums of $A,D_i$ on
each block by $(j-i)(2j-1)/\sqrt{3j-2}$ and $2(j-i)\sqrt j$
respectively, using the increasing bounds above. In every
matrix replace its edge factors under the square roots by their
block sums and use the lowest indices to bound $W$ as below.
For the pendant sum use the same prescription and bound its
omitted mass by $32 N^{-1/4}$ times the weight at the smallest
omitted index. This bounds both the traces and the squared
norms. Indeed every index occurs twice in a trace or a squared
norm, so its two edge square roots multiply back to the full
factor, which sums independently within that block.

For $x\le100$, keep $0\le k<1024$ in $B(x)^2$, adding
$[x(x+1)(x+2)]^2/(2(x+1023)^4)$ by $k+1\le2(k+x)$ in the
remainder. All indices involved here are singletons. Otherwise
use $B(x)\le1+x/4$, giving a decreasing upper bound on $W(d)$.
For integer $d\ge512$ round down to its leading nine binary digits
before applying this coarse bound. Every nonsingleton block has
$d\ge201$ even for its smallest single-edge weight, hence
$x>100$. Sum the retained beta terms rounded up in units
$10^{-92}$. Use root enclosures and weight, pendant mass and
matrix entry ceilings in units $10^{-46}$, then integer matrix
products. For $2/\pi$ use $200000/314159$ as in the matching
calculation.

## The connected six-label path

The same argument applies to the remaining connected five-edge
tree with two leaves. There are $6!/2=360$ placements of this
path, whose multiplicities in order are odd, even, odd, even,
odd by the six vertex parity conditions. Use its two central
vertices as pivots. All labels are active by connectedness.
The same residual, forest and flip tests apply, omitting
insertions. With $M=360$ and the smaller count over these
two pivots, (4) holds with the absent pair factor $J_q$
replaced by one. Formula (5) now has $6-o=3$ as the exponent
of $2/\pi$. Thus with $v_i=\sqrt{A_i}W(2i-1)$ in this paragraph,
$$
       T_{\rm path}=(2/\pi)^3 v^{\mathsf T}
                     (LL^{\mathsf T})^2 v.                  \tag{7}
$$
For its finite block bound, replace $A_i$ by each block sum
as before. The omitted squared norm of $v$ is bounded by
$\eta=16/N^2$, by summing $32i^{-3}$ over $i>N$.
Let $V$ be the squared norm of the finite block bound for $v$
plus $\eta$. Each of the three omitted indices between matrix
factors costs at most $\delta V(h+\delta)$ on the bare product.
Each omitted endpoint costs at most
$\sqrt{\eta V}(h+\delta)^2$, by restricting just its endpoint
vector.

## Chamber certificate

Use the [same 55,239 corner orbits](ternary.md#exact-certificate)
as for the other static bounds. For a fixed chamber the [integer
checker](cycle_pairs.cpp) reconstructs the admissible layouts and
the classes described above. Enumerate the interior labels in
the following local orders, using indices starting at zero.
Write $g_i$ for the chosen target index of a nonpivot row.

* For a square use the pivot first, its opposite second, then
  the two common neighbors in increasing label order and the
  separate pair in increasing order. Four consecutive choices
  of pivot describe the same support. The target code is
  $g_1-2+2g_2+4g_3$.
* For the triangle place the hub first, its two triangle neighbors
  in increasing order, then the pendant vertex, then the pair in
  increasing order. The target code is the sum of $2^{4i+g_i}$
  over the three nonpivot indices among the first four.
* For the path order from the smaller endpoint to the larger one.
  Use the sum of $2^i$ over the nonpivot rows with $g_i>i$.

These codes change one bit in the first and third cases and
two bits in the second case precisely when one tight choice
changes. All codes refer to a common pivot within a fixed placement.
When a preceding pivot has count $c$, it suffices to stop the
current greedy packing upon starting class $c$. This gives the
same minimum. The program works on slices of 512 orbits to bound
memory use.

For each family the first of the 256 integer prices is constant,
then come the eleven area prices and 244 tree prices with
[the same expectations](ternary.md#exact-certificate). The
checker verifies on every orbit
$$
        \left\lceil S_q/U\right\rceil
                \le c+L_{\rm area}+V_{\rm tree}
$$
for the stated integer unit $U$. This suffices to bound
$\mathbb E S_q$ by $U$ times the sum of the three expectations.

All three certificates use $U=10^6$. The [receipt](cycle_pairs.json)
gives the three signed price expectations separately. In the
last column we round the full right side of (4), or its path
version, upward in units of $10^{-8}$.

| Family and prices | Placements | $q$ | Largest $S_q$ | Upper bound on $\mathbb E S_q$ | Upper bound times $10^8$ |
|---|---:|---:|---:|---:|---:|
| [Square and pair](cycle_pairs4.txt) | 45 | 6 | 2,278,167,269,866 | $5000813240000/63$ | 66,853,880 |
| [Triangle, pendant and pair](cycle_pairs3.txt) | 180 | 6 | 1,605,650,293,849 | $3728038610000/63$ | 733,377,157 |
| [Path](cycle_pairs6.txt) | 360 | 5 | 1,048,405,682,620 | $3004848260000/63$ | 266,849,639 |

Thus the sum on these 585 placements is at most
$1067080676/10^8$ in the static mean. Together with
[stars and matchings](hulls.md), [two centers](two_centers.md)
and [three-leaf trees](forks.md), this bounds all supports
of size at most five from above. The bounds exceed the
[sufficient threshold](chambers.md#order-six) even before
the larger supports.

The recorded trace bound omits $2(2/\pi)^2$ for the square,
includes the two parity prefactors in (6) for the triangle,
and omits $(2/\pi)^3$ for the path. The recorded coefficient
includes all these factors, the placement count and the pair
bound where applicable. The separate chamber bound multiplies
this coefficient. Reproduce from this directory using the same
dependencies as [the path calculation](paths.md). The three
full orbit sweeps take substantially longer than their final
integer moment calculations. Use the optional argument
<code>--family square</code>, <code>--family triangle</code>
or <code>--family path</code> for a single sweep.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B cycle_pairs.py | cmp - cycle_pairs.json
~~~
