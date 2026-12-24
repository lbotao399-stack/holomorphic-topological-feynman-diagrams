# The fifth and sixth vector rows of the tenth pair

Take the [matched lift in all grades](high-ten.md), with
[J terms through four removed](ten-earliest.md). Use $J_0,J_2$
for its pure skew and two-spinor coefficients and $d_g,d_X$
for gauge splitting with abelian spinors and vector transport.
Write $P,Z,C$ for the ordinary ninth coefficients at zero, two
and four spinors, and $Z',C'$ for the
[metric subtractions](six-reduced.md). Thus $C(6)=C'(6)$
and $Z_7=Z'_7$. Denote the metric current by $D$, the symmetric
fourth trace by $C_4$ and bracket substitution away from the
old metric slots by $\delta=\beta-\beta_D$.

At five the pure term is zero after a boundary change. It is
gauge closed since $T^{[0]}(P,Z)$ starts at seven, and its skew
degree nineteen is odd. At six use the same gauge comparison
to put $J_0(6)$ in free currents. The pure metric class there
has been removed by the [closed adjustment](ten-pure.md#the-closed-adjustment).
Write $J_0(6)^{(1)}$ for the replacement of one metric slot by
the spin metric, summed over all choices.

The two-spinor row $J_2(5)$ is gauge closed since $T^{[2]}(P,Z,C)$
starts at six. Use the [uncut singleton comparison](../lower-nine/#reduction-to-point-transport)
on its seventeen skew letters. The representatives have $b$
exterior triple paths and $c$ exterior quintuple paths on one
spinor pair with no relative derivatives, and $s,r$ old currents
$D,C_4$ with unrestricted derivatives. In particular
$$
       3b+5c+2s+4r=17,\qquad b+c\text{ odd},\qquad c\le1 .
$$
We prove that one can keep only the rows
$$
\begin{array}{c|l}
 (b,c)&(s,r)\\\hline
 (1,0)&(7,0),(5,1),(3,2),(1,3)\\
 (0,1)&(6,0),(4,1),(2,2),(0,3)\\
 (3,0)&(4,0).
\end{array}                                                     \tag{1}
$$
These are upper bounds. The last row is the exterior product
of three paths in a single Clifford matrix.

## The gauge equation at six

Keep the four products of $C'(6)$, with every placement of
whole derivatives, as an insertion $\Phi$. Let $Q=[\Psi,\Psi]/2$
and $F=\partial A$ as in the [marked tangent calculation](weil-mark.md).
For the left gradient $Y$ in $Q$, take $\mathscr J A=-Y$ and
let $U_2$ be the two-spinor part of the oriented derivative
$\mathcal W'_{\mathscr R}(\mathscr J')$ at six, using only
the no-new-vector sites. At this count
$$
             G_0 C'(6)=d_g U_2+\mathscr J\mathcal W(\mathscr R).
                                                                    \tag{2}
$$
Indeed $\Phi$ is gauge invariant and its extra variation by
$\beta$ has three bracket entries. Hence the commutator identity
through two spinors applies with vector transport temporarily
omitted. Both spinor cuts on $\Phi$ are required, so the loop
has no cut on an old current. In computing $U_2$ one may hold
those spectators fixed by the same identity on independent
slots, then substitute their actual gauge-closed values. The
pure derivative of this insertion vanishes, since $Y$ is
linear in $Q$.

The last term of (2) is the pairing of $Y$ with the pure
initial wheel gradient. By the [initial cancellation](seven-cartan.md#the-tangent-primitive)
that gradient pairs with $Y$ as $\iota_R F$, where $R$ here
is the no-vector pure two-current tree. In $E_2,E_4$ this
replaces one bracket by $\iota_R F$ and gives a single triple
or quintuple contracted with $R$. On $E_2C_4$ the other trace
stays intact. On $B_3B_3$ one of the two triples becomes
a contraction of $C_4$ with $R$, leaving a single triple.
These are the [two-mark variations](two-mark.md#the-primitive).
The Euler derivative in $Q$ first transfers all derivatives
off the varied whole bracket. Restoring them by the product
rule differentiates the resulting whole factors. Transfer
derivatives off the last marked triple or quintuple by parts.
Thus every remaining term is a single-path representative
in the free gauge calculation.

Let $A$ denote the lowering tree replacing one vector by
two metric currents. The full equation at six is
$$
\begin{aligned}
 d_g\big(J_2(6)-J_0(6)^{(1)}+U_2\big)
   &=-d_XJ_2(5)-\delta J_0(6)-A Z'_7-\mathscr J\mathcal W(\mathscr R).
\end{aligned}                                                       \tag{3}
$$
The first spin-metric variation is $-\beta_D J_0(6)$.
The tree is on the entire vector coefficient of $Z'_7$,
which has just the [single paths](six-reduced.md) after the
previous changes. Every term on the right is in the actual
free subcomplex of the gauge comparison. Its injection into
gauge cohomology implies that the right side vanishes there
as a free expression. The gauge group on the left has sixteen
skew letters. The singleton-free representatives have odd
skew count by transpose, so this group is zero. Remove the
gauge boundary with its full vector and spinor partners. This
gives simultaneously
$$
  J_2(6)=J_0(6)^{(1)}-U_2,\qquad
  d_XJ_2(5)=-\delta J_0(6)-A Z'_7-\mathscr J\mathcal W(\mathscr R).
                                                                    \tag{4}
$$

## Multiple paths

Only a single path occurs on the right of (4), so all
multi-path coefficients are transport closed. Filter by total
Taylor degree of the old current jets. At determinant ten
use the [passive weights](../twelve/transport.md) at strict
degree five, two and zero, including the higher excesses at
five. Start with a complementary spatial type and remove
a potential column of height one or three, then a nonempty
horizontal strip for each corresponding current. Intersect
the result with $b$ exterior columns of height three and
$c$ of height five, allowing even the full tensor product.

The [support test](ten-six.py) treats the following
$(b,c;s,r)$ in addition to the last row of (1):
$$
  (3,0;2,1),\ (3,0;0,2),\ (2,1;3,0),\ (2,1;1,1),\
                  (5,0;1,0),\ (4,1;0,0).
$$
Only the first permits a passive class and then only at
strict degree and excess five. Retain one active two-form
and freeze the other two currents. For each possible exterior
type the [rank calculation](ten-six.log) gives
$$
\begin{array}{c|r|rrr}
 &\text{weights}&\text{incoming}&\text{middle}&\text{outgoing}\\\hline
 (3,3,1,1,1)&14&0&22&22\\
 (3,3,2,1,0)&28&0&44&44\\
 (3,3,3,0,0)&35&0&55&55
\end{array}
$$
These are the quadratic arrows on a single closed two-form
with the [rational products](../twelve/transport.md) through
degree six, checked separately at each weight. Full outgoing
rank after reduction proves injectivity in characteristic zero.
This proves (1). The last row of (1) still obeys its homogeneous
transport equation.

Use [simultaneous subtractions](../../twelve.md#the-actual-identity-and-simultaneous-changes)
at orders ten, eleven and twelve, preserving the full bracket
substitution on the four-spinor part at ten and both induced
contacts. No change to the ninth insertion was made.

~~~sh
for p in 1009 1013
do
  python3 -IB ten-six.py "$p" | cmp - ten-six.log
done
~~~
