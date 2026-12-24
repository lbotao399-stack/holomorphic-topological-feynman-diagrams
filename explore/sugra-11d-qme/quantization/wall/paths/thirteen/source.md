# The twelfth spinor source and the fourth derivative

Use the [simultaneous representatives](../four-spin/simultaneous-seven.md)
on the [matched bulk solution](../../thirteen.md). Let $H,J,K,L$
denote the ninth through twelfth wall defects. Write a superscript
in brackets for the number of spinor arguments. Keep vector
counts through **six**, including the outgoing equation. Write
$H=(P,Z,C,Y)$ through six spinors, with subscripts on these four
letters counting vectors. The [ordinary representatives](../four-spin/flag-sources.md#coefficients-needed-at-determinant-nine)
needed here are
$$
 P_8,\quad Z_7=Z'_7,\quad Z_8=P_8^{(1)},\quad
 C_6=C'(6),\quad C_7=(Z'_7)^{(1)},\quad
 Y_5=Y'_5,\quad Y_6=C'(6)^{(1)} .                               \tag{1}
$$
The superscript $(1)$ replaces one old metric current by the spin
metric and sums over its positions. The [fifth six-spinor
row](../four-spin/six-transport.md#the-orders-on-six-spinors)
includes whole derivatives on the product of the two marks.

## Actual equations and support

Let $T_i$ denote the successive positive-order wall derivatives,
with $T_1=T$. On the actual coefficients the two equations needed
below are
$$
\begin{aligned}
 -d_S L^{[2]}&=\beta L^{[0]}+(TK+T_2J+T_3H)^{[2]},\\
 -d_S K^{[4]}&=\beta K^{[2]}+(TJ+T_2H)^{[4]} .                   \tag{2}
\end{aligned}
$$
Here $\beta$ substitutes the spin bracket for a skew argument,
and $d_S$ is the abelian-spinor gauge differential with vector
transport. The [previous bulk solves](../../../odd/through-thirteen.md#from-the-auxiliary-equations)
remove the twelfth star through this range on every spinor
component. The earlier interior terms cannot enter either.

The following are sufficient **upper limits** on the old vector
count, with a dash for an absent term. Each entry is for the
complete operation including all orders of the background
interactions, and the column records the input spinor count.

| Output and operation | 0 | 2 | 4 | 6 | 8 or more |
|---|---:|---:|---:|---:|---:|
| $(TK)^{[2]}$ | 7 | 7 | 6 | — | — |
| $(T_2 J)^{[2]}$ | 7 | 7 | 6 | — | — |
| $(T_3 H)^{[2]}$ | 8 | 8 | 7 | 6 | — |
| $(TJ)^{[4]}$ | 7 | 7 | 7 | 6 | — |
| $(T_2 H)^{[4]}$ | 7 | 7 | 7 | 6 | — |

Indeed let $2j$ and $2j'$ be the old and new spinor counts.
Each loop graph at order $i$ has $\ell\le i$ loops. Let $b$ be
the number of bulk vertices and $p$ the number of positive-order
ones, with $p\le i-\ell$. At the wall mark of internal valence
$k\le\ell+1$ one must cut at least $2(j-j')$ spinor flags for a
positive loss. If $r$ spinor flags are cut there, at most
$r-2(j-j')$ spinors are external elsewhere. Follow just the
spin edges in the component of the mark, counting those
external flags as leaves. Every ordinary vertex has even
total spin valence. Summing valence minus two proves a lower
bound $j-j'$ on the cycle rank there. In a mixed graph this
rank must be strictly less than $\ell$, by the separate
dilations of open and closed edges. Trees cannot remove a pair
since the open part is a forest.

For $x$ old and $h$ new vectors the
[closed-edge bound](../../thirteen.md#internal-spinors-through-the-outgoing-equation)
now gives
$$
 x-h\le
 \min\big\{ k-2\max(j-j',0),\ 2p-b+\ell\,\mathbf1_{b\ge5}\big\}
$$
at positive loop number. With $p=0$ use $x-h\le0$ as well.
A tree loses at most one vector. These estimates give the
table, including the restriction on the seventh old vector.
In particular the six-to-four hexagon on $J^{[6]}$ in the
last equation of (2) is still present. Its successive
four-to-two hexagon vanishes on actual coefficients by
[exchange](../four-spin/six-contact.md#the-source-before-evaluation).
An arbitrary formal lift need not realize that cancellation.

The direct ninth contributions below five vanish in both
equations of (2), and the pure fourth derivative vanishes
through five. Here is the finer loop list from (1), with $0$
denoting trees. It lists candidate loop numbers **through**
the indicated output count.

| Operation and output range | $P_8$ | $Z_7$ | $Z_8$ | $C_6$ | $C_7$ | $Y_5$ | $Y_6$ |
|---|---|---|---|---|---|---|---|
| $(T_2 H)^{[4]}$ through 5 | — | — | — | 0,1 | — | 2 | — |
| $(T_2 H)^{[4]}$ through 6 | — | 0,1 | — | 0,1,2 | 0,1 | 2 | 2 |
| $(T_3 H)^{[2]}$ through 5 | — | 1 | — | 2 | — | 3 | — |
| $(T_3 H)^{[2]}$ through 6 | 1 | 0,1,2 | 1 | 1,2,3 | 2 | 3 | 3 |
| $(T_4 H)^{[0]}$ through 6 | 1,2 | 2,3 | — | 3,4 | — | — | — |

The one-loop possibility on $C_6$ in the fourth row uses an
order-two **wall** input. With only bulk background changes
a mixed one-loop graph cannot remove a pair.

## The pure fourth derivative

In the pure projection take the simultaneous reflection average
after the whole contraction. A scalar spin trace of dimension
$128$ on each closed path gives that answer except for products
of an even positive number of volume traces. In the last row of
the table the only candidate for such a product is the following
four-loop configuration.

At one and two mixed loops there is at most one spin cycle. At
three mixed loops the background change is in the bulk, and
there are $16-b\le15$ open edges. A spin action at an ordinary
vertex uses two spin half-edges. Each joined old pair contributes
at most one action, also using two spin half-edges. Hence there
are at most fifteen actions, fewer than the sixteen required.
At four loops the graph is all open with twenty-one edges and
eighteen vertices. The four spin flags of $C_6$ give four or
five internal flags in total at the mark. There are $8-k$
ordinary trivalent vertices and $9+k$ bivalent ones.

After suppressing bivalent sites, each of the two spin paths
returning to the mark uses at least one ordinary trivalent
vertex. Otherwise deletion of the mark disconnects the graph.
A spin cycle avoiding the mark needs at least two trivalent
vertices for the same reason. If such a cycle occurs it has
exactly two of them, and its two parallel arms use at most
$4+2=6$ skew actions. A return through just one trivalent vertex
which closes on a single old pair uses at most $4+1+1=6$ as
well. These [parallel-arm estimates](../four-spin/four-arms.md#the-relative-action)
apply with other arms fixed. Indeed changes of site assignments
on two arms of the same endpoints preserve all other currents,
the relative ideal loses the common voltage direction, and the
two incidence shuffles have identical sign for any fixed core.
A closed path through both old pairs alone gives a single
volume.

For two volume traces one is left with $k=4$, two returns with
two trivalent vertices each, and two skew links joining opposite
returns. Pairing the links inside the returns instead would
disconnect the graph on deleting the mark. There are thirteen
ordinary bivalent sites, and each return must contain at least
five since the old pair and the two trivalent endpoints give
only three actions. The two returns in this case close on the
two original pairs. Retain the product of the two volume parts
with its actual heat multiplicity, or use the full simultaneous
average on this configuration. A volume part means half the
difference of the traces on positive and negative chirality.
A product of two such differences is even. No assertion that
this last product is nonzero is needed.

For the pure third derivative on $J^{[0,2]}$ there is no
analogous exception. Two cycles would require three all-open
loops and one cycle disjoint from the mark. Each cycle needs
two distinct attachment vertices. There are only four units
of total excess of internal valence over two. Thus the disjoint
cycle has exactly two ordinary trivalent endpoints, giving the
parallel bound of six. An odd pure tenth coefficient starts at
eight and can enter only at one mixed loop, with no spin cycle.
An odd pure eleventh coefficient contributes no even pure
second derivative: a disjoint theta cycle again has at most
six actions. These arguments justify scalar traces for the
pure third derivative of the tenth pair and the pure second
derivative of the eleventh pair. The pure third derivative of
$J^{[4]}$ uses the [ordered operation](ordered.md), retaining
both chiralities there.

## Lift of the spinor source

Use the [constrained coefficient](../four-spin/simultaneous-seven.md#the-two-evaluation-kernels)
$\mathcal U$ at ten and put $F=\operatorname{res}\mathcal U$,
with the **full** affine residue and paired projections. Take
$Q$ to be any ordered Clifford lift of the extension of
$K^{[4]}$ by reflection and zero mixed chiralities. Put
$B=T^{[0]}(0,-)$ on a spin pair and use the ordered operators
$G,\Theta$ of [the two-copy calculation](ordered.md).
Write $J_{02},K_{02},L_{02}$ for the formal pairs of pure
even and two-spinor coefficients with the higher spinor
coefficients set to zero. The two-spinor components evaluate
in all grades. This is possible by the [symbol lifting
argument](../four-spin/second-source.md). The matched eleventh
equation through six need hold only in the quotient by
$m-l\ge7$, where $2m$ is the exterior degree and $l$ the
relative spinor order. Do not apply that quotient to
$K_{02}$ before the new derivative.

Set
$$
\begin{aligned}
 S_1(K_{02})&=T^{[2]}K_{02},\\
 O&=\text{a lift of }(T K^{[0],-})^{[2]},\\
 S_2(J_{02})&=\text{a lift of }(T_2 J^{[0,2]})^{[2]},\\
 S_3(H)&=\text{a lift of }(T_3 H)^{[2]} .
\end{aligned}
$$
Here $K^{[0],-}$ is the pure reflection-odd part. Take ordinary
scalar contractions in $S_2$ and $S_3$ through five modulo the
cutoff, as justified below. At six take lifts of the complete
answers after contraction. Such lifts exist by the orthogonal
invariant theorem applied to the even Clifford decomposition
on two spinors. The first derivative on $K_{02}$ evaluates
by open Clifford multiplication or a skew loop. The two-spinor
terms from the odd part of $\beta L^{[0]}$ have $m=7,l=0$
and are omitted only in the output quotient. Thus in this
quotient the following expression has zero evaluation:
$$
 \boxed{\ E=d_S L^{[2]}_{02}+\beta L^{[0]}_{02}
       +S_1(K_{02})+O+GQ+S_2(J_{02})+\Theta F+S_3(H).\ }          \tag{3}
$$
All summands have $27-h$ skew letters at $h$ vectors and
$60+h$ holomorphic derivatives. Using the paired fifth
coefficient after the [tangent adjustment](../four-spin/ten-four-ordered.md)
requires undoing the added $\operatorname{res}\mathcal L$ in
$\Theta F$. A low Laurent move may change $\Theta F$ in (3),
even though its further $B$ vanishes.

For $S_2$ a spin cycle is possible only on the theta. If
disjoint from the mark it has at most six actions. With the
mark in the cycle, through five only $J^{[2]}$ at five matters,
since a theta does not lower the vector count. This mark has
[a single bracket](../four-spin/ten-four-free.md) with no
relative derivative. Thus there are at most $4+2+1=7$
actions. The odd pure tenth input cannot enter here.

For $S_3$ through five use the third row of the loop list.
At one mixed loop there is no spin cycle. At two mixed loops
the cut on $C_6$ must consume two spin flags and a vector,
leaving two external spinors at that mark. A crossed pairing
opens the spin product, with no independent cycle since
a second cycle would exhaust the mixed graph. A closed trace
leaves the external pair on one bracket. Its missing volume
term acts on this bracket by exterior degree fourteen, with
relative order zero, hence lies in the omitted grades.
At three loops $Y_5$ uses the four internal flags at a
quartic mark and the two ordinary cubic endpoints of the
[third derivative](../four-spin/third-contact.md#topology).
Two separate closed traces use at most six actions each.
If the two returns join to one trace the remaining whole
external bracket again gives the omitted grade. When the
external spinors are on different old pairs, a closed trace
must use the single untouched pair and only one return, so
the same bound of six applies. This proves (3) through five.
The sixth equation retains the complete $S_2$ and $S_3$,
including the extra metric placements in (1).

The [replay](source.py) lists the cutoffs, loops, two-return
counts and the signs of [the formal derivative](variation.md).

~~~sh
python3 -IB source.py | cmp - source.log
~~~
