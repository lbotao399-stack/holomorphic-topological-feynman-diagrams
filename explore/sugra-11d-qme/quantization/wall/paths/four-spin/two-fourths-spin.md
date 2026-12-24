# The two-spinor eleventh correction before taking its primitive

Write $H$ for the rows of the ninth coefficient in the
[two-mark construction](two-mark.md), with their metric partners.
Thus the pure term has at least two old fourth traces, the
single bracket term at least one, and the four-spinor term uses
the associated double brackets or products. This includes the
[lower spectator counts](seven-rest.md#one-old-fourth-trace).
Let $U$ be their tenth tangent primitive, taken with just zero
and two spinors. Denote by $B$ the spinor-to-pure hexagon.
On these rows the two-spinor correction at eleven satisfies
$$
                 \pi_{11} B\big(T_2^{[2]}H-T^{[2]}U\big)=0 .
$$
The two summands vanish separately. This is a statement about
the source before a primitive of the two-spinor equation is chosen.

## The direct term

In the output of $T_2^{[2]}H$ the vector count is at least four.
A four-spinor input must lose two spinors and so can enter only
on the [open theta](../second-contact.md#which-graphs-can-consume-spinors).
Indeed in an open forest the spin edges from a mark cannot meet
again. Every ordinary vertex has zero or two spin flags, so each
such edge needs a different external spinor.

An intact cyclic fourth trace is killed after applying $B$, as
is any intact symmetric odd matrix of degree three or five by the
[short trace test](two-fourths.md#a-short-trace-test). In the open
tree a single cut leaves a fourth trace or such a matrix. The
bulk tree does not cut a skew input of the mark. In the mixed
forest every ordinary branch arriving at a skew flag carries a
Lie word unless it contains two external spinors. For a pure mark
with two fourth traces at most one can be affected. For a mark
with two spinors all external spinors are already needed by those
two slots and any skew branches are ordinary Lie words.

The theta mark has at most three internal flags. Two old fourth
traces therefore leave a fourth trace or a symmetric triple.
For four spinors at least two spin flags are internal. This leaves
at most one skew cut and so keeps a fourth trace, a symmetric
triple from it, or one intact odd matrix in a product of two
marked bilinears. Whole-product derivatives do not change the test.

For the remaining single bracket $B_j$ beside one fourth trace
only three skew cuts can escape, two on that trace and one on
$B_j$. The external spinors stay together in $Q=[\Psi,\Psi]/2$.
Deleting the trivalent mark leaves a connected tree, hence only
skew edges. Its one colour trace joins the two marked traces by
the first cut on each and can split one by the remaining cut.
There are at most two resulting traces including the one with
$Q$. Thus at most five closed cycles remain beside one spinor
matrix, since there are at most four old metrics. The hexagon
adds at most $\lfloor(1+5)/2\rfloor=3$ cycles.

## The induced term

Write $T_{\rm p}$ for the pure-input part of $T^{[0]}$ and
$\delta$ for the order-zero pair differential. Apply the
[second derivative identity](../second-contact.md) to $U$:
$$
       B T^{[2]}U=-dT_2^{[0]}U
                   -T_{\rm p} T^{[0]}U-T_2^{[0]}\delta U .
$$
Here $U$ has no four-spinor summand. The first term is killed
by the [tenth primitive count](two-fourths.md#the-tenth-primitive)
and commutation of the projection with $d$. For the second term
$T^{[0]}U$ has at most [nine cycles](two-fourths-source.md) and
its nine-metric term is zero by the [two-mark test](two-mark.md).
A skew loop adds at most one. The tree inserts at most two metric
cycles and preserves the earlier cyclic Lie degrees, proving zero.

The last term obeys the same estimates as $T_2^{[0]}U$.
In detail $dU_0$ has at most seven cycles. The bracket variation
$\beta U_0$ opens one cycle and pairs its remaining skew matrix
with the whole $Q$. Transfer the derivatives off $Q$. At most
six cycles remain. The abelian-spinor derivative $d_S U_2$
preserves the following three alternatives.

* There is an intact fourth trace.
* Two odd symmetric matrices are intact.
* There is one skew matrix on the whole $Q$ and at most six
  closed cycles, or a spin metric times the pure coefficient
  with one old metric removed.

For the second statement a differentiated whole odd matrix
transforms by the derivative of its commutator. Every term
therefore retains a whole jet of that matrix. Point transport
has the analogous product rule. For the third statement $d_S Q$
is a commutator or transport, and each skew splitting stays
on the original trace or path. For a spin metric with no fourth trace there were at most
four cycles after removing the old metric. The
[metric completion identity](all-source.md#the-input-after-metric-completion)
gives the negative bracket variation of that old metric, a
single skew matrix on the whole pair after integration by parts,
besides ordinary transport. The remaining alternative is the
original scalar spin metric on at most four cycles.

A spin theta can cut at most one further skew letter. Thus a
fourth trace leaves itself or a triple, and two odd matrices
leave at least one. A single matrix on the whole pair with six
cycles gives at most ten by the two-arm and cut bounds used
for $U$. This proves zero in the last term.

## A bound on the crossed block itself

For the mixed or skew block of $U_2$ with two intact odd labels,
a first hexagon in $T^{[2]}$ can remove both labels only by two
skew cuts. In that case let $a$ count the closed cycles and $2m$
the exterior Clifford degree of the result. Then $2a+m\le16$,
independently of the relative spinor order.

Indeed first treat the two odd labels as independent skew matrices
in the initial oriented wheel derivative. With at most four
ordinary gauge actions this gives $2a_0+m\le2+4$, excluding the
old metric currents. Here a cycle requires at least two skew
labels and a path at least one. In each surviving matching open
one letter inside each of the two labels. The new hexagon is
entirely skew and joins the two cuts by a commutator chain.
On the two index lines this reconnects the four ends of the
two original labels. One ordered term attaches a word on each
line, with the two possible pairings from the skew metric.
The exterior ends are unchanged. At most one new cycle can be
formed, by splitting one path or one cycle. The paths with no
remaining letter vanish by exterior antisymmetry. With $s\le4$
old metric factors this gives
$$
                           2a+m\le2s+6+2\le16 .
$$
This estimate is for the actual cut. An upper bound on $2a+m$
alone is not a differential quotient at unrestricted spinor order.
