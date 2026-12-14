# Sixth planar coefficient and a joint harmonic support bound

The [planar reduction](../../explore/five-d-cs-costello/order-six/planar/README.md)
passes. Testing the harmonic ratios for all three choices of corner
on the **same** pair of orders strengthens the bound to
$$
 \left|k_6^{\rm top}
  -\left(\frac{8602159457472377}{741451366656000000}
   -\frac{45836126184031}{41319521058816000}\pi^2
   -\frac{694295727959}{88148311592140800}\pi^4\right)\right|
 \ \le\ \frac{354929}{11059200},\qquad
 |k_6^{\rm top}|<\frac1{31}.
$$
This still allows either sign.

## Orientation and rank

For a connected ribbon of positive loop number $\ell$, cutting the
first scalar inverse-pair correction leaves the graph connected since
the edge is not a bridge. With $r>0$ cuts there are at most $r$
components. Euler's identity, the one occupied trace and the $r$
inverse rank factors then give at most $\ell-2$ extra rank powers.
For a tree the scalar correction has two traces. Hence the leading
one-trace coefficient uses precisely the uncut planar contraction.
A reversed cyclic vertex has bare sign minus and its determinant
changes sign. Gluing opposite momenta at a tree edge adds the two
ordered polygon areas, since the cross determinant is zero by
conservation. A noncrossing chord whose endpoints separate off
only internally paired slots contributes zero to that area.
Inductively, the common exponential of the external area divides out.
Positive geometric loop numbers are even in this sector, so the
first possible remaining odd coefficient above the linear one
appears only in the tree. Its determining differential is nonzero.
This proves the stated evenness after removing the exponential.
In particular $b^2=-1/4$ gives
$$
 k_7^{\rm top}-k_6^{\rm top}=
 k_4^{\rm top}/12+k_2^{\rm top}/120+17/20160
 =50851/40824000-130727\pi^2/1114767360.
$$

The [replay](2026-12-13-planar-six.py) uses the complete archived
six-loop color table to select the 68 nonzero leading graphs.
It then contracts a last-edge spanning tree on all fourteen vertices,
including the external slots. It tries every local cyclic order.
The remaining six chord pairs have to be nested or disjoint.
Opening a chord starts a new face, closing one returns to its
parent. Retaining the tree half-edges as tokens gives the full
dual incidences. All four external labels must be in the same
face. This gives two rotations per graph, 136 in total. The sign
is the permutation sign of the ordered cubic slots relative to
the four incoming slots followed by the ordered pairs of edge
endpoints, times a minus for each reversed local word. Each
orientation and word agrees separately with the archive.

## Detector

The four ordered tree cuts with the antipodal momenta give the
signed sums $(-2,2,-2,2,-2,2,-2)$ for orders $(j,6-j)$,
$j=0,\ldots,6$. Use one copy of each unordered pair and half for
$(3,3)$. Thus the sixth cubic enters with **minus two** on the
left of the equation with all contacts added and zero on the
right. Moving this term across gives the positive divisor two.
The same sign follows by substituting $(U,V,W)=(4,0,0)$ into
the matching-two column of the
[tensor identity](../../explore/five-d-cs-costello/order-six/tensor/README.md).
For the four-loop terms the area of the external polygon vanishes,
so the pair sum is minus half the square sum. The combined
multiplier before the divisor is $-3/20+1/8=-1/40$.

The replay takes the previously integrated theta and quadratic
sectors and the nine published geometric polynomials as inputs.
It checks the square relation separately in both channels. For
each solved graph it sums the 24 assignments against the actual
matrix-unit product, retaining the external sign and dividing
by twice the automorphism order. For graph zero it uses
$-[p_0,p_1]^3[p_2,p_3]^3/1481760000$ after stripping $\pi^3$.
The other eight evaluations use the indicated variable orders of
the archives. The nine separate signs and coefficient vectors
pass. The same calculation with the six monomials of graph 383
reconstructs all 405 mixed weights.

The remaining assignments are grouped only after reconstructing
the signed matrix products. A permutation of the four momenta
preserving opposite pairs is an integral linear transformation
with determinant $\pm1$, raised to power six. For an automorphism
the geometric sign equals the vertex permutation sign times the
sign of its edge-direction reversals. This follows by taking
determinants in the incidence sequence from cycles to edge
coordinates to zero-sum vertex coordinates, then multiplying by
the edge permutation sign. The signed orbit calculation reproduces
all 68 ordinary evaluations on 58 graphs plus the one mixed
evaluation.

## Sharper bound

In each ribbon the complementary directed face boundaries form a
unimodular cycle basis. The replay checks this by successive pivots
on edge columns incident to a single remaining face. Reading the
external face after entering each source gives three distinct
corners of area $1/2$ with one repeated. Hence the integral affine
map to $A=(0,0),B=(1,0),C=(0,1)$ preserves the absolute measure.
Each internal face point $(x,y)$ is harmonic with positive
conductances, the original resistances. All three barycentric
coordinates $x,y,z=1-x-y$ are harmonic. In any strict order of a
harmonic function each internal vertex needs a lower and a higher
neighbor, with allowed boundary incidences included. Tied values
and triangle boundaries have zero measure.

Put $r=x+y$ and $s=x/(x+y)$. For each vertex the measure is
$r\,dr\,ds$. Thus every pair of orders of the six $r$ values and
the six $s$ values has the same measure $1/(2^6(6!)^2)$.
First require lower and higher neighbors for $r$ at boundaries
$A$ and $\{B,C\}$, and for $s$ at $C$ and $B$. The latter removes
the inactive $A$ arcs. The ratio argument follows directly from
$$
 \sum_j t_{ij}v_i v_j
     \left(\frac{u_j}{v_j}-\frac{u_i}{v_i}\right)
 =v_i\sum_j t_{ij}(u_j-u_i)-u_i\sum_j t_{ij}(v_j-v_i)=0
$$
for harmonic $u,v$, where the terms with $u_j=v_j=0$ are omitted
on the left. Counting admissible orders by recursion on the set of
previously placed vertices gives the original total bound
$1241837/33177600$.

Two further harmonic ratios must simultaneously pass the same tests,
$$
 \frac{x}{x+z}=\frac{rs}{1-r+rs},\qquad
 \frac{y}{y+z}=\frac{r(1-s)}{1-r+r(1-s)} .
$$
The first has low and high boundaries $A,B$, omitting $C$.
It increases strictly when both $r$ and $s$ increase. The second
has low and high boundaries $A,C$, omitting $B$. It increases
strictly when $r$ increases and $s$ decreases. Thus a pair of
orders fixes fifteen comparisons in total across the two ratios.
Keep that pair only when each set of comparisons extends to a full
admissible order with the indicated boundaries. These are necessary
conditions. They need not characterize the realizable configurations.

For each of the three choices of $A$, the replay counts the remaining
order pairs by intersecting bit sets of admissible completions.
Exchanging $B,C$ just reverses the $s$ order and interchanges the
two extensions. Take the smallest count for each mode. The
[Gaussian section estimate](../../explore/five-d-cs-costello/order-six/logarithmic/count.md)
bounds the normalized integral by this restricted chord volume.
Indeed the positive-root count there is zero outside the support
and is bounded in expectation by $2^{-6}$ inside. The Gaussian
factor $(4\pi)^3$ therefore leaves $\pi^3$. Summing these volumes
with absolute detector weights gives the improved rational bound.
The explicit polynomial lies between $-114/10^6$ and $-113/10^6$
by alternating series for $\pi/4=\arctan(1/2)+\arctan(1/3)$.
The margin to the stated bound is at least
$1/31-354929/11059200-114/10^6=10823617/214272000000$.

In the [receipt](2026-12-13-planar-six.json) each detail row gives
the graph, momentum order, signed coefficient, earlier volume and
restricted volume. The two reversed embeddings agree for every row.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python -B 2026-12-13-planar-six.py | cmp - 2026-12-13-planar-six.json
~~~
