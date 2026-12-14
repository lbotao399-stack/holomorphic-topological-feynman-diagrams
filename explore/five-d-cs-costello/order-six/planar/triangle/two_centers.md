# The six-point trees with exactly two nonleaf vertices

The [sixth Hermite mean](hermite.md) includes 120 labelled trees
with one center of degree two and one of degree four, and 90
labelled trees with two centers of degree three. Let $H_{13}$ and
$H_{22}$ be their signed contributions respectively. The subscripts
count **leaves** on the two centers. We obtain the joint bound
$$
                       H_{13}+H_{22}<37/50
$$
including all multiplicities. We use a moment calculation for
a constrained product, including an exact two-leaf formula.

## Reduction to two maxima

Write $r=1$ or $2$, $m=4-r$. All four pendant edges have
positive odd multiplicities. The central edge has multiplicity
$n=2k+r-1$, $k\ge 2-r$, since both total center degrees are
odd. Use the [signed path argument](paths.md#a-signed-one-dimensional-integral)
with either center as pivot. Because the support is connected, all
labels are active. Hold fixed all four thresholds from leaves to
centers. At one center write $Y$ for its position, $V$ for the
other center, $P_i$ for its outgoing shares to its $r$ leaves,
$P_*$ for its share toward $V$, and $p_i$ for the corresponding
incoming leaf thresholds. Use
$$
 X_i=\frac{Y_{\mathrm{leaf}\ i}-p_iY}{1-p_i},\qquad
 A_i=\frac{(1-p_i)P_i}{1-\sum p_i P_i},\qquad
 B=\frac{P_*}{1-\sum p_i P_i}.
$$
The mean equations give $\sum A_i X_i+B V\le Y$ coordinatewise.
Define $G_r(U;X)$ for a nonnegative triple $U$ and points $X_i$
in the barycentric triangle as the maximum of $\prod a_i$
over $a_i\ge0$ with $\sum a_i X_i\le U$. Write
$$
 M_{r,n}(Y;X,V)^2=\max_{0\le s,\ sV\le Y}s^nG_r(Y-sV;X)
$$
and use zero if a residual point lies outside the triangle.

As for the paths, each contributing disk uses one interval after
omitting the nonpivot center and replacing the pivot equation by
its total incident weight. With the weight fixed to one, sum
the four leaf multiplicities using the [star series](star_bounds.md#integrating-the-star),
now with exponent $(n+r)/2$ at the first center and $(n+m)/2$ at
the other. The two factors on the interval are
$$
          \sqrt{\prod A_i}\,B^{n/2}
$$
and its counterpart at the other center. Use the differential of
the nonpivot factor as in the path integral. The multiplier against
the four arcsine measures is
$$
 c_k=\left(\frac2\pi\right)^3\left(\frac{\pi}2\right)^4
 \frac{(n+r-2)!!(n+m-2)!!}{n!}
 =\frac{\pi}2(2k+1)\binom{2k}k4^{-k}.
$$
The rescaled shares at each center have a common positive affine
denominator. They become affine in a monotone parameter, so their
product with positive powers is log concave. Its increasing
variation is bounded by its maximum.

At fixed generic positions each leaf threshold is at most the
smallest ratio of a leaf coordinate to the corresponding center
coordinate, strictly below one. Thus for fixed $n$ the leaf
series and its derivatives in the square roots of the outgoing
shares converge uniformly on the allowed domains. Each such
square root is monotone on the interval. The position-dependent
bound suffices to resum at fixed positions. For averaging
the signed series use the integrated absolute convergence in
[the Hermite proof](hermite.md).

Use the [path counts](paths.md#counting-possible-positive-contributions)
with all four residual hull tests, every incident pivot gauge, and
the union over possible tight targets at the nonpivot center.
A separator missing the pivot in its strict interior forces
singularity. A nonpivot degree-three vertex in the triangulation
forces a prescribed threshold. Exclude both cases. Pack the
remaining candidates by the same first-fit separation tests and
take the lesser count over the two pivots, adding its square
over the labelled supports of each type to obtain $S_{13},S_{22}$.

For independent uniform points $Y,V,X_1,\ldots,X_r,Z_1,\ldots,Z_m$
put
$$
 I_{r,n}=\mathbb E\big[M_{r,n}(Y;X,V)^2 M_{m,n}(V;Z,Y)^2\big],
 \qquad
 T_r=\sum_{k\ge2-r} c_k\sqrt{I_{r,2k+r-1}}.
$$
Cauchy–Schwarz in each leaf measure and the change to its residual
point give one factor $1/4$ per leaf in the second moment, as
[for the two leaves](paths.md#the-two-linked-maxima). Thus
$$
 H_{13}+H_{22}
 \le \frac{\sqrt{120\,\mathbb E S_{13}}\,T_1+
              \sqrt{90\,\mathbb E S_{22}}\,T_2}{16}.           \tag{1}
$$

## Two moments of the optimized product

Now take $U,X_1,\ldots,X_r$ independent uniform in the
triangle and set
$$
 D_r=\mathbb E G_r(U;X),\qquad
 J_r=\frac1r\mathbb E\sum_{i=1}^3 U_i^2 \partial_i G_r(U;X).
$$
Here $i$ indexes barycentric coordinates and the partial derivatives
use the homogeneous extension to all positive triples. The function
$G_r^{1/r}$ is concave by taking convex combinations of feasible
allocations and using concavity of the geometric mean. Thus it is
locally Lipschitz and differentiable almost everywhere.

For one leaf, $D_1=1/3$ and $J_1/D_1=1/4$ by the
[active-coordinate law](paths.md#the-two-linked-maxima). The
minimizing coordinate is the product of two independent variables
of density $6x(1-x)$ under weighting by $G_1$.

**Two-leaf formula.** One has
$$
 D_2=\frac{4\log2-2}{15},\qquad
 J_2=-\frac{253}{1575}+\frac{44}{175}\log2 .                   \tag{2}
$$
At a generic optimum, one or two of the three resource constraints
are tight. For just one, write $z,w$ for the two coefficients of
the tight constraint at coordinate $i$. The two allocations are
$U_i/(2z),U_i/(2w)$ by the maximum product rule at fixed cost.
At $U_i=u$ the measure of the remaining simplex including the
uniform density is $2(1-u/h)_+\,du$ after imposing the two slack
inequalities, $h=2zw/(z+w)$. For $J_2$ multiply the product by
$u$. Integrating and summing over three choices gives the
expectations over $z,w$ of
$$
                \frac{z^2w^2}{(z+w)^3},\qquad
                \frac{6z^3w^3}{5(z+w)^4}.
$$

For two tight constraints let their coefficient rows be
$(x,y),(z,w)$ and $\delta=xw-yz$. Write the allocations as
$q t,q(1-t)$, $0<q<1$, and put $v=1-t$. The two tight
coordinates of $U$ are $q(xt+yv),q(zt+wv)$ with Jacobian
$q|\delta|$. The remaining constraint is slack exactly for $q<1$.
The two partials of $G_2$ are $q(wv-zt)/\delta$ and
$q(xt-yv)/\delta$. Both are nonnegative precisely for $t$
between $y/(x+y)$ and $w/(z+w)$, by solving the two linear
equations. This condition suffices for optimality by the
supporting tangent inequality for the log product. Conversely a
negative partial would permit a feasible improvement by decreasing
one of the two tight coordinates in that solve.

Integrate $q$ with uniform density factor two and sum over three
unordered pairs. Use oriented limits $y/(x+y),w/(z+w)$ for $t$.
The resulting integrands are respectively
$$
 \frac32\delta\,t v,\qquad
 \frac35\left[(xt+yv)^2(wv-zt)+(zt+wv)^2(xt-yv)\right].
$$
Both change sign on exchanging the rows. Thus integrate instead
from zero to $w/(z+w)$ and double, in expectation. Conditional on
$z,w$ the variables $x,y$ are independently uniform on
$(0,1-z),(0,1-w)$ respectively. The remaining density is
$4(1-z)(1-w)$. For either the one-row or the two-row case, split
at $w=z$, swap $z,w$ on the upper half and set $w=a z$ on
the resulting lower half. After integration in $z$ the four
integrands for $0<a<1$ are
$$
\begin{array}{c|cc}
 &\text{one row}&\text{two rows}\\ \hline
 D_2 &\frac{2a^2(5-3a)}{15(1+a)^3}&
 \frac{(1-a)^2(5-3a)(a^2+4a+1)}{60(1+a)^3}\\[3pt]
 J_2 &\frac{4a^3(3-2a)}{25(1+a)^4}&
 -\frac{P(a)}{3150(1+a)^4}
\end{array}
$$
where
$P(a)=75a^8+68a^7-190a^6-148a^5-694a^4+1476a^3-338a^2-100a-77$.
Integrating these rational functions gives (2).

## A comparison with beta densities

Use probability weighted by $G_r/D_r$. For any coordinate $U_i$,
the expectation of every convex function on $[0,1]$ is at most
its expectation for the mixture
$$
             \tfrac23\mathrm{Beta}(1,r+2)
             +\tfrac13\mathrm{Beta}(r+1,2).                   \tag{3}
$$
The beta density with parameters $a,b$ is proportional to
$z^{a-1}(1-z)^{b-1}$.

To prove this, fix $X$ and the relative proportions of the two
other coordinates. Along the remaining segment $z=U_i$ the weight
is $h(z)^r(1-z)$ for $h=G_r^{1/r}$ concave. Match both mass and
mean by $k(z)^r(1-z)$ with $k$ nonnegative affine. This is
possible since $h(z)/z$ is decreasing and $h(z)/(1-z)$ is
increasing, giving the two endpoint mean bounds by comparing
monotone density ratios. Interpolate between the two affine
endpoints and adjust scale. Unless the two weights coincide,
$h-k$ is positive on an interval with a sign change at both
ends by concavity and the matched first two moments. Subtracting
the secant through those two zeros from any convex test proves
that its integral increases under the replacement.

Expand $k(z)^r$ in powers of $z,1-z$ with nonnegative coefficients.
This gives a mixture of $\mathrm{Beta}(j+1,r-j+2)$, $0\le j\le r$.
For a convex test, its expectations are convex in $j$. Indeed
these laws are the $(j+1)$-st order statistics of $r+2$ independent
uniforms. Conditional on the neighboring two order statistics the
middle one is uniform between them, so its expected test value
is at most the average of the tests at the neighbors. Thus one
can replace each law by the two endpoints preserving the mean.
Averaging gives (3) since symmetry restores mean $1/3$.

Also $J_r/D_r\le(r+1)/(r+3)$. Integrate the divergence of
$U_i^2(e_i-U)G_r$ on the triangle. The field is tangent on its
boundary and its unweighted divergence is $2U_i-4U_i^2$.
Equivalently first cut off at all coordinates at least
$\epsilon$ and let $\epsilon$ decrease to zero. The flux tends
to zero, and $0\le U_i\partial_i G_r\le rG_r$ by homogeneity
and monotonicity. This gives
$$
 J_r/D_r=\frac3r\left((r+4)\mathbb E_{G_r} U_i^2-\frac23\right),
$$
where the subscript denotes normalized weighting. Apply (3) to
the square. In particular we may use the following upper bounds
for $D_r,J_r/D_r$:
$$
 (1/3,\,1/4),\qquad(51506/10^6,\,4/15),\qquad
 (6615/10^6,\,2/3).
$$
For $D_3$ use the [three-leaf estimate](star_bounds.md#integrating-the-star)
$G_3\le g^3/27$ with the same binomial truncation.

## Joint derivative estimate

For fixed $Y,V$ the function $s^nG_r(Y-sV;X)$ has zero
endpoints on the allowed interval and is log concave. Its maximum
is the integral of the positive part of its derivative. Use $t$
for the trial value at the other center. As in the
[path calculation](paths.md#the-two-linked-maxima) put
$$
 Y-sV=(1-s)U,\qquad V-tY=(1-t)W .
$$
The residuals $U,W$ are independent uniform points with inverse
Jacobian $((1-s)(1-t)/(1-st))^2$. Differentiating first at fixed
$Y,V$, the first positive part is
$$
 n s^{n-1}(1-s)^r G_r(U;X)
 \left(L_r-u_r\sum_i \lambda_i W_i/U_i\right)_+ ,
$$
where
$$
 L_r=1-\frac{rst}{n(1-st)},\qquad
 u_r=\frac{rs(1-t)}{n(1-s)(1-st)},\qquad
 \lambda_i=\frac{U_i\partial_iG_r(U;X)}{rG_r(U;X)}.
$$
The three weights sum to one. The analogue $L_m,u_m$ exchanges
$r,s$ with $m,t$. Differentiability on almost all joint inputs
suffices by the change of variables. The positive parts of the
derivatives also give the variation up to the endpoints by taking
limits of interior intervals and using continuity.

Under independent normalized weighting by $G_r$ and $G_m$,
apply Cauchy–Schwarz to the two remaining positive parts.
For the first squared factor, convexity bounds its expectation by
$$
        \mathbb E\left(L_r-u_r W_i/U_i\right)_+^2
$$
where $i$ is now sampled with the weights $\lambda_i$. This
$U_i$ has mean $J_r/D_r$. The independent $W_i$ has the same
law for each index. By (3), an upper estimate for this convex
decreasing test of $W_i$ uses the mixture with parameter $m$.
When $m=3$ further replace $\mathrm{Beta}(4,2)$ by
$\mathrm{Beta}(3,2)$, which is stochastically smaller by the
density ratio. Denote the resulting density by $f_m$. Thus with
$h=\min(m,2)$,
$$
 f_m(z)=\tfrac23(m+2)(1-z)^{m+1}
        +\tfrac13(h+1)(h+2)z^h(1-z).
$$
These three polynomials are decreasing on $[0,1]$. The
[replay](two_centers.py) checks nonpositive Bernstein coefficients
of their derivatives on the three subintervals split at $1/2,2/3$.

Consequently the expectation in the comparison density is increasing
and concave as a function of $U_i$. Indeed the cumulative
distribution $F_m$ extended as one past the endpoint is concave
on $[0,\infty)$. For $L,u>0$ write
$$
 \int_0^1 (L-u z/a)_+^2 f_m(z)\,dz
       =\int_0^L 2(L-v) F_m(a v/u)\,dv .
$$
The zero cases are immediate. By Jensen we may therefore replace
$a=U_i$ by the upper bound $\mu_r$ on $J_r/D_r$ given above. Put
$$
 Q_{r,m}(L,u)=\int_0^1(L-u z/\mu_r)_+^2 f_m(z)\,dz .
$$
The final bound is
$$
 I_{r,n}\le D_rD_m\int_0^1\!\!\int_0^1
 \frac{n^2(st)^{n-1}(1-s)^{r+2}(1-t)^{m+2}}{(1-st)^2}
 \sqrt{Q_{r,m}(L_r,u_r)Q_{m,r}(L_m,u_m)}\,ds\,dt.             \tag{4}
$$

## Finite checks and tails

Use (4) through $k=8$. Split both variables at
$1-(j/288)^2$, $0\le j\le288$. Integrate the two separate
polynomial weights exactly. The $L$ values are bounded above at
both lower endpoints, $u_r$ below at lower $s$ and upper $t$,
$u_m$ below at upper $s$ and lower $t$. Skip boxes with a
nonpositive upper bound for either $L$, including the singular
corner. Bound $(1-st)^{-2}$ at the upper endpoints elsewhere.
Integrate the comparison polynomials exactly to
$\min(1,\mu_r L/u)$ for positive inputs. Use outward rounding
in units of $10^{-20}$ for the weights and arguments and integer
square roots with upward rounding for upper estimates.

For $9\le k\le400$ use the upper bound one on the square root
in (4). Expanding $(1-st)^{-2}$ gives
$$
 I_{r,n}\le D_rD_m n^2 (r+2)!(m+2)!
  \sum_{j\ge0}\frac{j+1}{(n+j)_{r+3}(n+j)_{m+3}}
$$
where $(a)_d=a(a+1)\cdots(a+d-1)$. Bound the sum starting
at $j=1024$ by $1/[8(n+1023)^8]$ by comparison with
$(n+j)^{-9}$. For $k>400$ the same comparison starting at
zero gives $\sqrt{I_{r,n}}<n^{-3}$. Moreover
$c_k<2\sqrt k$ by $\binom{2k}k/4^k\le1/\sqrt{3k+1}$ and
$\pi<355/113$. This leaves at most $1/(6\cdot20^3)$ in the
series for each $T_r$. The [receipt](two_centers.json) gives
$$
         10^9 T_1<10185719,\qquad 10^9 T_2<16405249 .
$$

The [enumeration](two_centers.cpp) uses the
[corner orbits](ternary.md#exact-certificate) and
[prices](two_centers.txt) with constant first entry as
[in the joint bound](hulls.md). Use the four leaf masks
starting at the least significant end in label order within
each side, the smaller leaf group first. For equal groups put
the group of the lower-numbered center first. The maximum
square sums are $20422,21950$ respectively. On every orbit
$$
 1000(2S_{13}+3S_{22})\le -99999917+L_{\rm area}+V_{\rm tree}
$$
with statistic means $-12942053455433/3150$ and $147640781788/35$.
Apply weighted Cauchy–Schwarz to (1). It gives
$$
       H_{13}+H_{22}\le
       \frac1{16}\sqrt{\frac{4373880991}{450000}
                         (60 T_1^2+30 T_2^2)}
           <\frac{37}{50}.
$$
Subtracting these supports from the remaining sum of the
[matching and star estimate](hulls.md) leaves a signed sum $R$
with
$$
 46080 k_6^{\rm top}< R-\frac{22326960107}{15445382400}.
$$
A bound $R\le36/25$ would suffice. This includes the three other
six-vertex trees, the four-cycle or triangle with pendant edge
accompanied by a disjoint pair, and the larger supports. The [three-leaf estimate](forks.md) handles 720 more trees.
Its bound alone exceeds the sufficient threshold.

An [independent check](../../../../../notes/reviews/2026-12-13-two-centers.py)
integrates the four rational functions in (2).
Reproduce the receipt with the dependencies of the path calculation.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B two_centers.py | cmp - two_centers.json
~~~
