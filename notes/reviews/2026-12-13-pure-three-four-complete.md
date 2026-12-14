# Full coupled rank and propagation in relative degree three

The [exceptional fourth-order calculation](../../explore/physics/3d-induced-level/pure_three_four_complete.md)
passes. I checked the reciprocal ratios $b=1/2,-1/2$ with all
intermediate and target pole primitives in one coupled matrix.

## Exact ranks

Use the full [ordinary operator](../../explore/physics/3d-induced-level/special_fourth.py)
with the [negative exponent interpolation](2026-12-13-pure-three-rank.md#independent-matrices).
It still applies at order four since the scalar can be consumed
only at a single endpoint. Multiplicities of the zero jet $B$
are in divided powers. Write $X,Y,Z$ for the source, intermediate
and target primitive terms. The [replay](2026-12-13-pure-three-four-complete.py)
loads the columns of
$$
 (Z,Y,X)\longmapsto
 (D Z+Q_2Y+Q_4X,\ D Y+Q_2X,\ D X)
$$
in these three successive groups. Thus it never needs to select
a basis of the intermediate cohomology or a choice of lift.
The column counts are $5669,1277,35$.
The [cumulative ranks](2026-12-13-pure-three-four-complete.json)
are

| Ratio | With $Z$ only | Then $Y$ | Then $X$ |
|---|---:|---:|---:|
| $1/2$ | 3980 | 4789 | 4816 |
| $-1/2$ | 3978 | 4788 | 4815 |

The last increment is 27. Of these, 23 come from the classical
source differential. At this weight the second differential is
zero by the [previous exact calculation](2026-12-13-pure-three-rank.md).
Thus the fourth-order rank is four. The two independent
one-ghost columns at excess seven have ranks $346\to348$
and $345\to347$ in the second-order test. This excludes a
pure one-ghost survivor there independently of the curl argument.

## Extension to all weights and counts

On double poles the first-jet derivative $T=\partial/\partial B_1$
commutes with both parts of $D$. Its commutator with overall
differentiation is $P=\partial/\partial B_0$. On the simple
divided-power bases of partner degrees zero and one, $P$ is
the identification with count one lower. The target of this
identification still has at least three slots, sufficient for
the one-mark classification. Hence $T$ lowers a positive
derivative order with exactly that order as multiplier and is
onto these two rows. If a primitive is needed for a
$B_1$-independent term, its $T$ derivative is a cycle. Subtract
a cycle hitting this derivative's class, then use polynomial
integration in $B_1$ to subtract a boundary killing the remaining
exact term. This checks that the primitive can be taken
independent of $B_1$.

For the double curl the three-mark cycle relation and commuting
slot derivatives show that each unmarked operator kills it.
The free momenta therefore occur through their sum only.
A positive power would have a monomial linear in one free
position since there are at least two such positions. This
would require $B_1$. The absence of free momenta then forces
both poles simple. The highest overall derivative is now detected
in those same free positions. After removing incoming images
at other derivative orders by the explicit partner primitive,
injectivity of overall differentiation on partner cohomology
removes the factor at the chosen order. Here the lowering
commutator acts at strictly positive spin. The one- and two-ghost
tests then separate by overall derivative order since their
primitives can again be taken independent of $B_1$. This proves
the propagation step including its boundary count of four.

Finally $P^{a-8}$ commutes with all terms through fourth order
since no coefficient contains $B_0$. It preserves the divided
source representatives and their overall derivatives on these
intervals. Thus a lift at higher count would already be a lift
at count eight, contradicting the rank calculation. Combined
with the [last sixth obstruction](../../explore/physics/3d-induced-level/pure_three_six_complete.md)
this gives zero relative degree three at all counts $a\ge10$
after order six for the stated real charge range.

~~~sh
python3 -B 2026-12-13-pure-three-four-complete.py | cmp - 2026-12-13-pure-three-four-complete.json
~~~
