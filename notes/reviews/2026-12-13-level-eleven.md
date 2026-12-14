# Spin eleven with all descendants present

I checked the [neutral discrepancy](../../explore/physics/3d-induced-level/level_eleven.md)
with every monomial of spin eleven retained. This removes the need
to infer a fourth-order map from the quotient by total derivatives.
The [program](2026-12-13-level-eleven.py) works over the rationals
at charges $(1,b)$ for $b=3,-3,2,-2$. Exchanging flavours gives
the corresponding reciprocal cases.

## Independent operators

Order the ordinary jets by $B,\phi_1,\phi_2,\psi_1,\psi_2,c$.
The last three types anticommute, and only positive ghost jets
occur. Write $R$ for the degree counting partners and ghosts and
$a$ for the count of $B$ and partners. The spin is the sum of $a$
and the derivative orders. Take the [ordinary-jet action](2026-12-13-d4lift.py)
for the classical differential $D$ and the two-loop term $Q_2$.
In the nonzero-level matter calculation a single ghost at the
right is replaced there by the corresponding derivative of
$\sum q_i\phi_i\psi_i$, lowering its jet order by one.

For $Q_4$ select either four cycle slots or five fan slots.
The sign bringing the selected subword to the left counts exactly
the odd pairs with a spectator before a selected slot. On this
subword use the [two-orientation Wick calculation](2026-12-13-special-fourth.py),
with all labelled spoke placements and the reflection divisor.
The previous table suffices through total cycle jet order two.
At $R=3$ and $a=5$, four selected $B$ jets leave at least two
spectator ghosts. These cost at least three jets, permitting total
selected order three. At $a=4$ four selected $B$ jets instead
leave three ghosts costing at least six. The additional ordered
moments at order three are evaluated with the
[Coulomb derivative recursion](../../explore/physics/3d-induced-level/coulomb.py)
times $1/630$. In particular there is no exchangeability factor
multiplying the already labelled Wick sum.

## Raw ranks

For the nonzero-level matter complex the raw degree-four dimension
is 312 and the incoming and outgoing ranks are 279 and 30,
leaving three classes. All degrees above four are exact. For $D$
the complete nonzero degree-four cohomology consists of dimensions
$1,3,1,3$ at counts $0,1,2,4$. Again every higher degree is
exact. The calculation also tests the vanishing of degree-three
classical cohomology at every count at least eight.

For each of the following intervals of counts in degree three,
use $D$ on the diagonal, $Q_2$ for a drop of two within the
interval and $Q_4$ for a drop of four. Keep all target monomials.
The [receipt](2026-12-13-level-eleven.json) gives the ranks and
pivot counts for each target count in descending order.

| Counts | Inputs | Rank | Target pivots |
|---|---:|---:|---|
| $1$ | 151 | 46 | 46 |
| $1,3$ | 2,216 | 1,118 | 1,070, 48 |
| $1,3,5$ | 3,325 | 1,679 | 560, 1,070, 49 |
| $0$ | 5 | 0 | 0 |
| $0,2$ | 1,009 | 424 | 424, 0 |
| $0,2,4$ | 2,895 | 1,442 | 1,016, 425, 1 |
| $4$ | 1,886 | 1,016 | 1,016 |
| $4,6$ | 2,401 | 1,245 | 228, 1,017 |

Each highest-count pivot is classical. A new pivot at lower count
is an image after killing all intervening components of the
column by other columns. More precisely the number of pivots
at count $h$ is the dimension of the image with counts at most
$h$ modulo the image with counts strictly below $h$. Comparing
successive intervals with the same bottom therefore takes the
obstruction modulo all corrections from lower sources.

At count one, two additional classes are hit from count three,
and one more from count five after cancellation at counts five
and three. The order-four rank is
$$
                  1679-1118-560=1 .
$$
At count zero there is no order-two hit and a single order-four
hit. At count two the single class is hit from count four.
At count four the rank from count six is
$1245-1016-228=1$, with no later source by the classical test
at counts at least eight. No outgoing classes remain in any of
these targets. Thus the final quantum degree-four answer is two.

The [all-spin comparison](../../explore/physics/3d-induced-level/level_all.md)
and the low-count dimensions give $0,3,42$ in degrees zero through
two. The raw dimensions $56,985,4424,7031,4420,1033,63$ give
Euler characteristic $-86$. Consequently the degree-three answers
are $127$ and $128$. With $x$ recording degree, the difference
of the relative series, quantum minus nonzero-level classical,
is $-x^3-x^4$.

~~~sh
python3 -B 2026-12-13-level-eleven.py | cmp - 2026-12-13-level-eleven.json
~~~
