# The ambient correction at thirteen metric factors

Use the [two-spinor differential](../clifford.md) $d_S$ and the
[spinor hexagon](../spin-contact.md) $B=\sum_{j=0}^5 B_j$. Its
$j$th part adds $j$ positive vectors and $5-j$ skew letters. Let
$\pi_{13}$ retain exactly thirteen cyclic factors of Lie degree two.
At $h$ vectors let $E$ have two spinor arguments, $27-h$ skew letters
and $60+h$ spatial derivatives, and $R$ have $31-h$ skew letters and
$65+h$ derivatives. Suppose
$$
             d_SE=0,\qquad dR=-BE\qquad(h\le6).                   \tag{1}
$$
For the second equation it suffices to have its projection by
$\pi_{13}$. The spinor equation may be taken modulo $m-l\ge7$,
with $2m$ Clifford degree, $l$ relative momentum order and $m-l$
odd. The following comparison concerns the formal ambient symbols.

There is a cochain $U$ of degree twenty-eight, counting the two
spinors, satisfying $d_SU=E$ in the quotient below through six.
Then
$$
                \pi_{13}(R-BU)                                     \tag{2}
$$
is closed through six. Its class is independent of $U$ and of the
simultaneous boundary changes
$$
             (R,E)\longmapsto(R-dC-BY,E-d_SY).
$$
It has a representative at five vectors on thirteen closed
two-forms. This conclusion includes the outgoing transport equation.
Even when $R,E$ are evaluation-kernel errors, $U$ here need not
be in that kernel.

## The ambient comparison

Use $a$ closed cycles and $L=2a+m+l$. Discard $L<21$, cyclic
Lie degrees above two and, at $L=21$, open Lie degrees above one.
The [trace count](../spin-contact.md#projection-to-nine-degree-two-factors)
gives at most $a+\lfloor(m+5-j)/2\rfloor$ cycles in $B_j$.
Equality with thirteen at $L=21$ forces $l=j=0$ and all new
cycles to pair two factors. Open Lie degree greater than one
then gives a higher cyclic Lie degree, by the [adjoint
test](../four-spin/nine-spin.md#pure-input). These exclusions
and $m-l\ge7$ are differential subspaces killed by $\pi_{13}B$.

At $L=21$ take splitting first, at fixed cycle count and relative
order. Only metric currents and $x\le5$ first-jet singleton
paths survive. The [singleton homotopy](../four-spin/nine-spin.md#the-whole-last-level)
divides by $x+l=21-2a>0$. The cutoff $m-l\ge7$ removes none
of this page. Thus the entire last level contracts. The
[replay](ambient.py) checks both orders of the homotopy on each
momentum monomial, up to permutation of the singleton directions.

Above this level first lift off the cutoff $m-l\ge7$. At fixed
relative order the [open and cyclic classes](../spin-reduction.md#the-two-filtrations)
have $x,b,c$ singleton, triple and quintuple paths and $s$ metric
currents. With $q$ counting skew letters,
$$
 q=x+3b+5c+2s,\qquad m=x+b+c,\qquad L=2s+m+l .
$$
In the omitted grades $b+c\ge2$ and
$L\le q+x-b-3c-7\le q-4$. At $q\le28$ the entire list above
twenty-one is
$$
 \begin{array}{c|rrrrr|r}
 q&x&b&c&s&l&L\\\hline
 28&5&3&0&7&1&23\\
 27&5&2&0&8&0&23 .
 \end{array}
$$
For a lift of the degree-twenty-nine equation the error has degree
thirty, so $h=28-q$ in this table. For a closed difference in
degree twenty-eight its error has degree twenty-nine, $h=27-q$.
In either case take only nonnegative $h$. Counting the singleton
column once and each momentum index separately there are at most
five additional exterior factors. The [point contraction](../marked-scaling.md#point-assertion)
has base weight at least $120-50=70$, and applies to every row.
The last outgoing transport test is at two vectors. Finite descent
in relative order therefore removes these errors inside the omitted
grades, without changing the projected contact.

Without that cutoff the [singleton comparison](../spin-reduction.md#removing-the-spinor-derivatives)
leaves $l=x=0$, $b+c$ odd. At $q\le27$ the remaining possibilities
are
$$
   (q,b,c,s)=(27,1,0,12),\quad(27,0,1,11),\quad(25,1,0,11).
$$
At degrees twenty-nine and twenty-eight these have respectively
$h=27-q$ and $h=26-q$ where nonnegative. Each vanishes by the
same point contraction, with one exterior factor and outgoing
degree at most three. Consequently both degrees are acyclic
through six vectors. In the gauge calculation alone the same
lists give vanishing at $20\le q\le24$, since a cutoff error
has at most twenty-five skew letters there.

By $dB=-Bd_S$, (1) now gives $d\pi_{13}(R-BU)=0$. Changing
$U$ by $d_S V$ changes (2) by $d\pi_{13}BV$, and under a
simultaneous boundary one can take $U-Y$. Finally the [free
current comparison](../../projection.md#returning-to-the-bulk)
places gauge cohomology in the sole degree twenty-six. Subtract
full boundaries by ascending vector count below five. At five
the gauge representative has precisely thirteen free metric
currents, and the sixth equation gives its transport closure.

## The last gauge pair

If the kernel pair in (1) already vanishes through four, then
$d_g^S E_5=0$ and $d_g R_5=-B_0 E_5$. Here the superscript
denotes the positive gauge part of $d_S$. Choose
$d_g^S U_5=E_5$ in the ambient quotient at skew degree twenty-two,
with no lower components. The correction is the cochain
$$
                        \pi_{13}(R_5-B_0U_5).
$$
Any difference in $U_5$ is a gauge boundary by the degree
twenty-one vanishing. Its pure image is zero as a cochain since
a primitive would have only twenty-five skew letters. The same
calculation kills gauge pair boundaries. The outgoing adjusted
error $E_6-d_X^S U_5$ is gauge closed at twenty-one skew letters
by (1), so it admits the required ambient primitive at six.

For the [transported point image](../twelve/joint.md#the-corrected-metric-projection)
take unrestricted spinor momenta before integration. The positive
vector variation of the pair is $(d_X R_5+B_1E_5,d_X^S E_5)$
with ambient primitive $-d_X^S U_5$. Its image equals the vector
variation of the corrected cochain, since $\pi_{13}d_g B_1U_5=0$
by the same twenty-five-letter bound. This applies also to the
auxiliary projective actions on half-densities, by the [point
identity](../spin-ten/endpoint.md#the-image-at-a-point). The
translation and projective splittings in the cited image
comparison apply unchanged in these higher degrees. Thus
the point image injects after integration and its generators are
bounded by those of $H^{26}(K)$ and $H^{22}(K_S)$, with one
additional determinant on the spinor group. Here $K$ and $K_S$
are the pure and spinor evaluation kernels, and the superscripts
count skew letters only. This bound alone does not show that
the image has zero fifth transport cohomology.

~~~sh
python3 -IB ambient.py | cmp - ambient.log
~~~

## An incoming source at five

The preceding ambient correction also accepts a family of incoming
errors. We give hypotheses at a point because the transport condition
on the family is essential to this argument. Let $M$ be a point
coefficient space free over translations, with homogeneous generators
of finite multiplicity in each derivative degree, acted on by positive
vectors. Use a linear-equivariant choice of generators. Assume higher
Taylor action sends generators to combinations of translates of strictly
lower generator degree. Write $d_M$ for transport on this coefficient.
For translation-linear operators, including explicit vector arguments,
use
$$
                 \partial L=d_{\rm out}L-(-1)^{|L|}L d_M .
$$
Let $T$ have two-spinor output with $q=23$ skew letters at zero
explicit vectors, and $F$ pure projected output with $q+4$.
Each explicit vector reduces the corresponding skew count by one.
Suppose through two explicit vectors
$$
             \partial T=0,\qquad \partial F=-\pi_{13} B T .
 \tag{3}
$$
The pure expression $F$ may be zero. Require that the input
generators in derivative degree $r$ are polynomial subquotients
on $r$ first-derivative indices, and that the operator $F$ and
the two-contact expression below have positive spatial determinant
gain $p$ after pairing with the dual generator. In particular
$p=1$ for the inclusion of a two-spinor source with unchanged
derivative order, and $p=2$ for a four-to-two hexagon followed
by the two-to-zero hexagon.

There are operators $J,Z$ through one explicit vector satisfying
$$
             \partial J=T,\qquad \partial Z=F-\pi_{13} B J .
 \tag{4}
$$
Indeed solve for $J$ through two by ambient gauge vanishing in
degrees $23,22,21$, ascending in explicit vector count. Each
right hand side is closed by (3) and the equations already solved.
Then the right hand side for $Z$ is closed by (3) and the odd
contact identity. Its initial gauge degree is twenty-seven, so
its zero-vector part has a primitive in degree twenty-six.
After subtracting the operator boundary, the one-vector term has
gauge degree twenty-six, with its transport equation at two.
At degree twenty-six there are precisely the thirteen closed
two-form jets on the gauge page, with no incoming gauge boundaries.

Apply the [free coefficient calculation](../four-spin/triple.md#universal-operators-on-the-paired-error)
on these jets. At each generator degree the lower degrees have
already been removed. The dual of the current input generator
uses only upper tensor slots. For $v$ vertical ghosts and $b$
vertical upper slots, the base scaling weight in the
[point contraction](../marked-scaling.md#point-assertion) is
$10(p+v+b)>0$. The complement of the rank-four locus has
codimension three. Hence the required degree-one class is zero.
Correct the zero-vector primitive by a gauge cocycle in degree
twenty-six. This solves (4), since the target one step earlier
has pure degree twenty-five and is zero. This last observation and
the same point contraction in degree zero imply uniqueness of the
projected primitive for fixed $J$. For $q=22$ with the same
hypotheses, use ambient degrees $22,21,20$. Now the initial pure
term already has degree twenty-six. The degree-zero contraction
says $F_0=\pi_{13} B_0 J_0$ as cochains.

In particular let $D$ start at five vectors with $d_M D=0$
through six, and take the projected equations
$$
                  d_SE=T D,\qquad dR=-\pi_{13}B E+F D .
$$
Then $E-JD,R-ZD$ satisfy (1) through six in the ambient and
projected quotients. In (2) use $R-ZD$ and a primitive of $E-JD$.
For $T=-G$ on a transport-stable family of closed four-spinor
inputs with $\pi_{13} BG=0$, this gives the incoming correction
with the positive paired-error convention. With an additional
gauge differential on the paired coefficient and a lowered
seventh error, use the separate [inflow calculation](../thirteen/inflow.md).

For a single gauge-closed $T_5$ in degree twenty-three with
$\pi_{13}B_0 T_5=0$, one can always solve the two zero-vector
primitive equations by the degree-twenty-three and degree-twenty-seven
vanishings. The one-vector assertion above uses (3) on the
coefficient family. The relation
$B_0 d_X^S T_5=-d_g B_1T_5$ illustrates why zero-vector
annihilation alone does not supply that hypothesis.
