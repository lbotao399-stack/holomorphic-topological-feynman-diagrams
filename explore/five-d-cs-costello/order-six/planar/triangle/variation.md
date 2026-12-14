# Two free rows cost at most twice the product of their maxima

This extends the [one-variable variation argument](paths.md#a-signed-one-dimensional-integral)
from an interval to a polygon. The bound keeps the sign of the
integral. It does not count possible tight neighbors separately.

## A planar inequality

Let $h(x,y)=x^a y^b$, $0<a\le1,\ b>0$. For any compact convex
body $K$ in the open positive quadrant the positive variation of
$h$ around its boundary is at most
$$
                            2\max_K h .                       \tag{1}
$$
Here the positive variation is the supremum of sums of positive
increments over ordered subdivisions. On a closed curve it equals
the negative variation and is independent of traversal direction.
The factor two is sharp. For a horizontal span $[\epsilon,1-\epsilon]$
take arbitrarily thin rectangles along $x+y=1$ with ends tending
to those two abscissas. Each long side traverses the full hump
up to errors tending to zero as $\epsilon$ decreases to zero.

**Proof.** It is enough to treat polygons by inscribing the
subdivision vertices, including three noncollinear vertices if
necessary. Traverse the lower boundary from left to right. From the
bottom of the left face to the leftmost minimizer of $y$, the
lower boundary is a nonincreasing convex graph $y(x)$, starting
at some $x=r$. The remaining arc has positive variation at most
$\max_K h$. Indeed both coordinates first increase weakly along
the remainder of the lower boundary and the right face. The
upper boundary is a concave graph and $h$ there is log concave
as a function of the abscissa. Finally the left face descends.
Hence there is at most one increase followed by one decrease.

On the first arc replace $x$ by $s=x-r$, and write $v(s)=y(r+s)$.
Differentiating on each linear piece gives
$$
 \frac d{ds}\{(s+r)^a v(s)^b\}
       \le\frac d{ds}\{s^a v(s)^b\},
$$
since $a\le1$ and $v'\le0$. Write $u=v(0)$. For $s>0$ use the
maximum on the chord from the initial point to the moving point,
in shifted coordinates,
$$
 F(s)=\max_{0\le z\le s}
 z^a\left(u+z\frac{v(s)-u}s\right)^b .
$$
Convexity of $v$ makes this nondecreasing. Convexity of $K$
puts the unshifted chord in $K$, so $F\le\max_K h$. We claim
$$
 F'(s)\ge \left(\frac d{ds}\{s^a v(s)^b\}\right)_+ .          \tag{2}
$$
The subscript means positive part. For an endpoint maximum the
claim follows by equality of the values and monotonicity.
At an interior maximum put $m=(v(s)-u)/s<0$, let $z$ be its
abscissa and put $w=u+m z$. Then $a w+b z m=0$, so
$$
 F'(s)=b z^{a+1} w^{b-1}\frac{v'(s)-m}{s}.
$$
Both derivatives in (2) before taking positive part depend
affinely on $v'(s)\in[m,0]$. At $m$ the right derivative before
clipping is nonpositive because $s$ is past the chord maximum.
At zero the left derivative is $a z^a w^b/s$ and the right
derivative is $a s^a v(s)^b/s$. The claimed inequality follows
by the definition of $F$ and interpolation. All differentiations
are only needed almost everywhere. On each linear piece the
endpoint criterion is $(a+b)v(s)\ge b u$, and $F$ is continuous
with $F(0)=0$. Integrating (2) proves that the first arc costs
at most another $\max_K h$.

## Application to the oriented integral

On an open bounded convex polygon let $g_0,g_1,g_2$ be positive
products of positive powers of ratios of affine functions.
In each product the denominators are the same positive affine
function, possibly different between products. Assume the
products are bounded by $M_0,M_1,M_2$, respectively. Suppose
$g_2=A^a B^b$ with the exponents of (1). Then in either orientation
$$
               \int g_0\,dg_1\wedge dg_2
                  \ \le\ 2 M_0M_1M_2 .                       \tag{3}
$$

First restrict to a compact subpolygon in the interior. Suppose
$(A,B)$ is a nonsingular projective change of coordinates. Its
image polygon is convex and the common-denominator forms of the
other products persist. In particular $g_1\ge c$ cuts out a convex
region for every $c>0$. Indeed on each line a common denominator
can be removed by a monotone reparametrization, leaving a log
concave product of affine functions. If the denominator varies,
use its reciprocal as parameter.

Slice the integral at regular values $c$ of $g_1$. In coordinates
with first variable $g_1$ the slice integral is that of
$g_0\,dg_2$ along all the level arcs, oriented consistently as
parts of the boundary of the same convex region. This follows
from the change of variables formula, using local charts on the
regular set. The critical set contributes zero to the two-form,
and critical values have measure zero. Tangencies to sides and
vertex values can also be omitted. In either orientation the
positive contribution to the slice is at most $2M_0M_2$ by (1).
Integrate over $0<c<M_1$. The negative part satisfies the same
bound by reversal.

In the singular case perturb the three affine forms giving
$(A,B)$ to make them independent on the homogeneous coordinate
space. The perturbed functions and first derivatives converge
uniformly on the compact polygon, so the positive and negative
bounds pass to the limit. Exhaustion by compact subpolygons
gives absolute integrability and (3) on the full polygon.
Only the separate positive and negative bounds are used to get
the constant two in (3).

## Exact tests

The [checker](variation.py) uses twice the exponents as integers,
so every interior maximum along a side has rational location and
rational squared value. It encloses the square roots by adjacent
multiples of $10^{-18}$. For the sum of positive increments this
costs at most one unit per interval. The [receipt](variation.json)
includes 6,000 polygon and exponent choices and a thin rectangle
on which the ratio of positive variation to maximum exceeds
$1999/1000$. It also checks the mixed-exponent inequality (3) of
[the row comparison](downset.md) on 3,360 nonparallel pairs
using the [two-block integrals](holder_rows.md#rational-controls).

~~~sh
python3 -B variation.py | cmp - variation.json
~~~
