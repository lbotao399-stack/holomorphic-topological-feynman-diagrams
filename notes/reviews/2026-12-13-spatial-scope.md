# Six and seven loops in the extremal spatial family

The [signed evaluations](../../explore/circuit-general/source-support/ladder.md)
and [word bound](../../explore/circuit-general/source-support/weight.md)
extend the [support result](../../explore/circuit-general/source-support/README.md).
That result obtains nonvanishing by a pointwise determinant and sign.
The new calculation integrates it and controls arbitrary original
current words in this source frame.

## Core and values

Suppressing bivalent paths gives two paths of length $d$ between
the terminals, a direct terminal edge, and $d-1$ rungs between
corresponding interior vertices. For $d=5,6$ these graphs are
simple and cubic with 10 and 12 vertices respectively. All
deletions of at most two vertices leave each connected, as checked
in the [replay](2026-12-13-spatial-scope.py). They cannot arise
from a series and parallel enlargement of a smaller simple core.
After series suppression a nontrivial parallel replacement either
has parallel edges or admits its two attachment vertices as a
separator. The cubic cores are distinct in particular from $K_5$
and $K_{3,4}$.

I checked the factor $1/(2q)$ by differentiating the metric
determinant and integrating the directional derivative of $U^{-q}$.
For each lowered edge the factor $alpha-1$ restores
$Gamma(alpha)$ from $Gamma(alpha-1)$. Dividing the product by
$d(d+1)^2$ gives $((d-1)!)^d(d!)^2$. The radial normalization
$1/Gamma(q)$ is already in the final plane measure. For each
replacement pair the replay checks all consecutive clusters
at each of the three hubs, including the singletons. The smallest
margin is one on both graphs.

The coefficients agree separately with the alternative
[six-loop](2026-12-13-source-support-six.md) and
[seven-loop](2026-12-13-source-support-seven.md) Euler receipts and
the [reflected endpoint calculation](2026-12-13-support-seven.md).
For an independent sign test take a trial rational tail $R(m)$
for each zeta series, with highest inverse power $p$. The replay
checks every coefficient of
$$
 m^p(m+1)^pig(R(m)-R(m+1)-m^{-s}ig).
$$
All are nonpositive for the lower trial, nonnegative for the upper.
The tails tend to zero, so summing from $m=64$ proves the bounds
without an asymptotic remainder assumption. Exact interval arithmetic
gives floors $-1231949987,112780$ after multiplication by $10^{24}$.
This comparison uses the recorded rational coefficients and does
not assert independence of zeta products.

## Word bound

I checked the power shift by comparing the even moments of the
angular measure. For a link of power $p=q-1-j$ the two terms on
the right of the shift have relative coefficients
$(p+2k)/p$ and $-2k/p$ on the angular moment of order $2k$.
The extra radial powers are covered by the gain in kernel decay.
In the shifted input the internal determinant expansion raises
a link by at most one per shift. Positivity gives separate
convergence. The local exponent bounds for the output of the
unit link are $2-q$ at each finite hub and $-1$ at infinity
as detailed in the [endpoint review](2026-12-13-support-weight.md).

A complement of a spanning tree on the subdivided graph selects
an independent set of $d+1$ cycle columns. After suppressing
bivalent paths these columns are incidence columns on $d+2$
vertices, so every such term meets the last vertex. Thus $j$
insertions raise its incident sum by at least $j$ while raising
the half-dimension by $j$. The exact surplus after lowering is
at least $d-3-j$. The triangle elimination therefore gives the
improved bound through that length. For unrestricted lengths the
path theorem on all $d$ points gives $2d-1$.

These results support one combined increment under A3 for the
evaluations and the arbitrary-word theorem. The earlier support
bound and its determinant earn no repeat credit. Arbitrary source
polynomials and other primitive cores remain open.

~~~sh
python3 -B 2026-12-13-spatial-scope.py | cmp - 2026-12-13-spatial-scope.json
cd ../../explore/circuit-general/source-support
python3 -B weight.py | cmp - weight.json
~~~
