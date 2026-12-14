# Six-label trees with three leaves

In the [sixth Hermite mean](hermite.md) these supports are
subdivisions of a three-leaf star with arm lengths $1,1,3$ or
$1,2,2$. Each has two automorphisms, hence 360 placements. Write
$H_{113}$ and $H_{122}$ for their signed contributions. We obtain
a convergent bound including **all multiplicities**,
$$
                    H_{113}+H_{122}<5.634 .
$$
This is a first bound for these 720 supports. It exceeds the
[sufficient threshold](two_centers.md) even before allowing for
the other unknown supports. The useful reduction is to two
scalar beta moments and an orientation count independent of
the multiplicities.

## Summing the leaves on a polygon

In order along the path of nonleaf vertices use labels $0,1,2$
and denote by $a,b,c$ their respective numbers of leaves.
Use $(2,0,1)$ for the first shape and $(1,1,1)$ for the second.
The two path edges have multiplicities $k,l$. The pendant
multiplicities must be odd, so the allowed pairs are exactly
$$
 k=3-a,5-a,\ldots,\qquad l=2,4,\ldots .
$$
With all pendant multiplicities temporarily one, the three row
degrees are $d_0=k+a$, $d_1=k+l+b$, $d_2=l+c$.

Use a [single offset](offsets.md) at a center $p$. Connectedness
requires all labels active. For each leaf $i$ with center $j$
fix the outgoing threshold $\theta_i=t_{ij}/m_i$ where $m_i$ is
the total incident length. Write $Y_i$ for positions and use
$$
 X_i=\frac{Y_i-\theta_iY_j}{1-\theta_i},\qquad
 T_j=m_j-\sum_{i\text{ leaf at }j}\theta_i t_{ji},\qquad
 A_{ji}=\frac{(1-\theta_i)t_{ji}}{T_j},\quad B_{jh}=\frac{t_{jh}}{T_j}.
$$
Here $h$ ranges over adjacent centers. The mean rows put each
$X_i$ in the triangle and give the componentwise bounds
$$
                \sum_i A_{ji}X_i+\sum_h B_{jh}Y_h\le Y_j .   \tag{1}
$$
Use zero contribution if any $X_i$ is outside. Let
$g_j=\prod_i\sqrt{A_{ji}}\prod_h B_{jh}^{q_{jh}/2}$ where
$q_{jh}$ is $k$ or $l$ on that edge. Let $M_j$ be its maximum
under (1) and nonnegative shares.

Use the gauge $m_p=1$ at the pivot. On any disk that can
contribute regularly the two remaining center rows are free,
so the three leaf equations and gauge cut the equilibrium
space in an affine plane. Positivity gives a convex polygonal
region, possibly unbounded. Use either a compact exhaustion or
a projective change to the unit total length section. All
shares retain positive common affine denominators row by row.
The [path argument](paths.md#a-signed-one-dimensional-integral)
with two free rows gives the following oriented integral, writing
$u,v$ for the other centers:
$$
 \frac{\prod_{j=0}^2(d_j-2)!!}{k!\,l!}
 \left(\prod_{i\ {\rm leaf}}d\alpha(\theta_i)\right)
                  \int g_p\,dg_u\wedge dg_v ,
 \quad d\alpha(t)=\frac{dt}{\pi\sqrt{t(1-t)}} .                \tag{2}
$$
Indeed the gauge is positive on the radial direction. For
each free row the differential of the tight outgoing share
carries the determinant sign and every other threshold integrates
over a lower interval. Summing over tight choices differentiates
the whole product. The orientation includes the disk and Hermite
signs and is independent of those choices.

More explicitly write $P_{ji}=t_{ji}/m_j$ before changing shares.
At row $j$ a leaf multiplicity $2r_i+1$ adds the series factor
$(\theta_i P_{ji}/2)^{r_i}/r_i!$ after removing the first
square roots and the measure $d\theta_i/(2\sqrt{\theta_i})$.
The ratio of the center double factorials is
$2^{\sum r_i}(d_j/2)_{\sum r_i}$ with rising factorials.
Thus the series supplies $(1-\sum_i\theta_i P_{ji})^{-d_j/2}$,
giving precisely $g_j$ with the measures in (2), since
$(2/\pi)^3(\pi/2)^3=1$.

At fixed generic positions each $\theta_i$ is bounded away from
one by the minimum ratio of the leaf coordinates to the center
coordinates. At fixed $k,l$ the series and their first derivatives
in square roots of shares therefore converge uniformly. To integrate
the differentiated series, use any pair of original shares from
the two free rows. Their ratio equations are affine at prescribed
values, hence give at most one regular solution. By change of
variables the absolute area in the two square roots is at most one.
This bounds every pair of differentials in the expansion, including
near a face. The positive coefficient bounds are uniform over the
fixed leaf thresholds after extracting their integrable measures.
Grouping by $k,l$ and then averaging positions is permitted by
[absolute convergence of the integrated Hermite terms](hermite.md).

## Variation and sign counts

For the first shape use $p=0,1$. For the second use all three
pivots. In each case there is a nonpivot endpoint with one
leaf. Its product has two factors with one exponent $1/2$.
The [boundary variation inequality](variation.md#application-to-the-oriented-integral)
therefore bounds the integral in (2) from above by
$2 M_0 M_1 M_2$.

Count possible positive disks as in the
[path packing](paths.md#counting-possible-positive-contributions).
Test the [alternating forests](matching.md) on the original
shares. The three leaf targets are fixed. Take the union over
tight choices at the two nonpivot centers, requiring a positive
forest rooted at the pivot for **every** incident gauge. Discard
disks with a nonpivot of degree three or any separator whose
strict interior misses the pivot. The sign test applies before
the pendant sum, whose coefficients are positive. When it fails
the signed integral cannot be positive. For simultaneous use
of the candidate disks, pack by conflicts on the three residual
leaf hulls at the same thresholds. No sign exclusion for flips
of disks with different free thresholds is needed.

For each placement take the least packing count $F$ over the
permitted pivots. The signed value agrees across pivots after
summing disks and integrating thresholds by the offset identity.
The product of maxima and the three measures on the right of
the bound are common to all these pivots. Write $S_{113},S_{122}$
for the respective sums of $F^2$ over placements.

## The determinant on a path

For the second moment of the bound, apply Cauchy–Schwarz
in the three measures $(1-\theta_i)d\alpha(\theta_i)$.
Changing leaves to $X_i$ contributes the Jacobian
$\prod_i(1-\theta_i)^2$. Thus the same measures remain, each
of mass $1/2$, and all six points are independent uniform points
as in the [two-center calculation](two_centers.md). This gives
$1/8$ outside the square root. Apply the triangle inequality in
the space of square integrable functions to sum over $k,l$.

Bound each $M_j^2$ by the integral on its allowed shares, with
exponent one per leaf and exponents $k,l$ on the indicated
center edges. The [many-row formula](downset.md#integrating-many-rows)
cancels $k!\,l!$ in (2) after the square root. With
$$
 w(d)=(d-2)!!\sqrt{\frac{2}{(d+2)!}},\qquad
 U_{abc}=\sum_{k,l}w(k+a)w(k+l+b)w(l+c)
              \sqrt{\mathbb E\det(I-B)^{-2}},
$$
we obtain
$$
 H_{113}+H_{122}\le
 \frac{\sqrt{360}}4
 \left(U_{201}\sqrt{\mathbb E S_{113}}+
       U_{111}\sqrt{\mathbb E S_{122}}\right).                \tag{3}
$$
Here $B$ is the center share matrix after integration. The two
endpoint shares $X,Z$ have beta laws with parameter pairs
$(k,3+a),(l,3+c)$. The middle row sum $R$ has parameters
$(k+l,3+b)$, and its fraction $V$ to the first endpoint has
parameters $(k,l)$. The four variables are independent, by the
Dirichlet density or direct change of variables. The determinant
is $1-R(VX+(1-V)Z)$. Convexity gives
$$
 \mathbb E\det(I-B)^{-2}\le
 \frac{k\,\mathbb E(1-RX)^{-2}+l\,\mathbb E(1-RZ)^{-2}}{k+l}.
$$

For independent beta variables with parameters $(x,r),(y,s)$
put $m_n(x,r)=(x)_n/(x+r)_n$. The required expectation is
$\sum_{n\ge0}(n+1)m_n(x,r)m_n(y,s)$. Keep $n<48$ and bound
the remainder by
$$
 m_{48}(y,s)\left(
 \frac{(x+r-1)(x+r-2)}{(r-1)(r-2)}
 -\sum_{n<48}(n+1)m_n(x,r)\right)
$$
by monotonicity and the beta integral with $r$ lowered by two.
Round the moments and the full parenthesis upward to multiples
of $10^{-20}$. Use upper square roots by integer comparison.

## Series tails and finite certificate

For odd $d\ge3$, $w(d)\le(3/2)(d+1)^{-7/4}$. Check $d=3$
and use
$$
 \frac{w(d+2)}{w(d)}=\frac{d}{\sqrt{(d+3)(d+4)}},\qquad
 d^4(d+3)^5\le(d+1)^7(d+4)^2
$$
by expansion. Hence the sum of the endpoint factors on either
side over its one index is at most
$(3/2)2^{-7/4}\int_1^\infty t^{-7/4}dt<3/5$.
For $j=\max(k,l)>290$ bound the square root of the determinant
moment by $(j+4)/\sqrt6$ using the endpoint alone in each beta
pair. The center factor and the endpoint factor at $j$ are
together at most $(9/4)j^{-7/2}$. Sum over which index attains
the maximum, allowing ties twice. For either parity the sum
of $j^{-5/2}$ is at most $\frac12\int_{289}^\infty t^{-5/2}dt$.
Thus each tail costs at most $2/(5\cdot17^3)$, giving
$$
 10^{10}U_{201}\le68161877,\qquad
 10^{10}U_{111}\le42768720 .
$$

The [checker](forks.cpp) uses the [same 55,239 corner orbits](ternary.md#exact-certificate)
and [prices](forks.txt) with constant rank price as in the
[two-center bound](two_centers.md). The first shape puts the
two leaves sharing a center in increasing order. The second
puts the endpoints in increasing order. Store leaf hulls in
center order, starting at the least significant end and padding
the unused fourth mask with all nine bits set. The respective
maximum square sums are 147,559 and 115,945. On every orbit
$$
 1000(3 S_{113}+2 S_{122})\le -99999951+L_{\rm area}+V_{\rm tree}.
$$
The two statistic means are $501793428573/700,-3917081312/7$.
Consequently $\mathbb E(3S_{113}+2S_{122})\le40085331673/700000$.
Weighted Cauchy–Schwarz in (3) bounds the square of its right side by
$$
 \frac{360}{16}\frac{40085331673}{700000}
 \left(\frac{U_{201}^2}3+\frac{U_{111}^2}2\right).
$$
For the six-label path and the disconnected five-edge supports, the
[remaining estimates](cycle_pairs.md) give a bound over all multiplicities.

The [receipt](forks.json) rounds the resulting upper bound to
$5633656/10^6$. Reproduce from this directory with

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B forks.py | cmp - forks.json
~~~
