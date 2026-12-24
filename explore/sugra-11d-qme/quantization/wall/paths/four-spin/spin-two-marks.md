# The degree-twenty-seven equation on two marks

Take the [two-mark rows](two-mark.md) $H$ with their lower spectator
counts, and their indicated tangent primitive $U=(U_0,U_2)$ including
the metric partners. Use the [deficit quotient](spin-deficit.md)
through seven vectors and, at exactly $L=17$, remove also open paths
of Lie degree at least three as in the [last symbol](nine-spin.md#pure-input).
Indeed only singleton insertion and same-path closure can preserve
$L$ in a positive spinor gauge action. The latter takes such a path
into cyclic Lie degree at least four. At the contact equality each
path is paired to a single further skew letter. Hence this additional
quotient is differential stable and invisible to $\pi_{11}B$ in
degree twenty-six.

Let $S$ be any linear combination of the two summands
$$
                  T_2^{[2]}H-T^{[2]}U
$$
with any additional terms satisfying (1) of the
[deficit calculation](spin-deficit.md). The following implication
holds on formal cochains, with or without the $f\ge7$ cutoff:
$$
      d_S S=0\quad\Longrightarrow\quad
      S=d_S V,\qquad \pi_{11}B V=0 .                              \tag{1}
$$
Both differential equations are in the stated quotient. The last
equality holds on a lift of the primitive and is independent of its
discarded terms. In particular it holds before taking a pure
cohomology class. No individual closure of the displayed difference
is assumed.

We use $a$ closed cycles, $m$ open paths, $l$ the degree in the
centered spinor momentum $\zeta=(r_2-r_1)/2$,
$R=2a+m$, $L=R+l$ and $f=m-l$. The operations $C_I,O_i,D,H$
below are those of the [centered symbol](spin-centered.md), using
$H$ for its homotopy when applied to a source component. The skew
jets are $F_i=\partial_i A$ and $A_{ij}=\partial_i\partial_j A$.
The exterior form $F=\partial A$ enters $C_4=[F,F,F,F]_4$,
$B_p=[Q,F,\ldots,F]_{p+1}$ and $E_j=[Q,Q,F,\ldots,F]_{j+2}$,
where $Q=[\Psi,\Psi]/2$ and the subscript is the symmetric trace
degree. Here $j=2,4$ and $p=j+1$.

## Where the two highest values of R can occur

The [direct second term](two-fourths-spin.md#the-direct-term) has
either an excluded matrix or trace, or $a\le5,m=1$.
We list the cuts on $U$. Write $s\le4$ for the old metric count,
$s\le3$ when the quintuple is present. In the list a matrix paired
with the whole $Q$ has relative order zero, by integration by parts.

* The pure term $U_0$ has at most seven cycles. Its tree producing
  two spinors keeps a fourth trace, or starts on at most five
  cycles and adds at most one closed metric besides the spin
  metric. In the loop without a fourth trace the two odd labels
  on the single chain have to be cut separately. Treating the
  endpoint matrices of the new spin segment independently gives
  at most five labels including its ordinary actions. Reconnecting
  the two index lines of the cut word can split at most one cycle.
  Thus $R\le2s+5+2\le15$. With an intact fourth trace both cuts
  must be on it, leaving at most $s+2$ old cycles.
* In $U_2$ the mixed and skew blocks with two odd labels require
  the [crossed cut](two-fourths-spin.md#a-bound-on-the-crossed-block-itself),
  giving $R\le16$ and $R\le14$ at $m=6$. Two labels still suffice
  on the tree lowering the vector number from four to three.
  With an intact fourth trace both skew cuts must be on this trace.
  The new loop has only skew and transport actions and leaves at
  most two cycles in its place. On a scalar spin metric or a
  whole $Q$ this gives $R\le15$, since there were at most six
  cycles including that trace. On a mixed block of $E_j$, or
  a skew block of the gradient of $B_p$, it leaves at most $s+2$
  cycles besides that block.
* A scalar spin metric without a fourth trace has at most four
  old cycles. A whole $Q$ without a fourth trace either has at
  most $s$ cycles on a single chain, or is in an entire $B_p$
  with at most $s+2$ cycles. This is the
  [skew derivative of the tangent](two-mark.md#two-spinor-term-of-the-primitive).
  The tree adds at most two cycles. The extremal tree on $B_p$
  has $R=L=17$ and is excluded by open Lie degree even at three
  vectors. Two skew cuts add at most one cycle. Two spinor cuts
  preserve the matrix in $B_p$. On the single chain count its
  spin matrix, at most three ordinary actions and the two
  spin endpoints attached by an adjoint string. Commuting the
  spin matrices through one endpoint leaves only those four
  labels on the outside and the two index lines, as detailed
  below. With no old word on these lines $R\le2s+4$. The same
  bound works for a scalar spin metric. One spin and one skew
  cut on a spectator cycle preserve $B_p$ when present. Otherwise
  the cut loses a cycle and gives at most six labels including
  the segment and the matrix on $Q$. Finally the mixed cut on
  the single chain itself leaves its two index lines and at
  most four ordinary actions, giving $R\le2s+4+4\le16$.
  At $m=6$ both lines must be open and no cycle was added, so
  $R\le14$. The mixed cut on the entire $B_p$ remains to test.

Thus only the following blocks can reach $R\ge17$. Write $a_0$
for the closed cycles outside the indicated block. In each case
$2a_0\le14-j$. The two cuts on the fourth trace of $U_0$ have
$j=2$. There are five ordinary sites.

| Block | Ordinary spinors | Other ordinary sites | Order of the marked operator |
|---|---:|---:|---:|
| Mixed on $E_j$ | 1 | 4 | 0 |
| Mixed on $B_p$ | 1 | 4 | 1 |
| Skew on the gradient of $B_p$ or on $C_4$ | 2 | 3 | 1 |

In the first row move derivatives off the whole $E_j$ before
taking the gradient in $Q$. In the second move them off $B_p$
before taking its mixed Hessian. Likewise in the third use the
first variation of $C_4$ or the gradient in $Q$ before varying
one of the remaining $F$'s. The marked derivative in the last
two rows acts on the skew slot and is alternating with the $j$
explicit first jets. When the displayed block is inside $U_2$
and the next loop cuts $C_4$ twice, derivatives on the whole
$C_4$ use just the sum of the momenta on that second loop's
external labels. In particular they add no derivatives to the
ordinary sites of the displayed block.

## The two index lines

In each row there is a symmetric trace on $j$ explicit skew
letters and two adjoint slots. Its slots are connected to two
spin actions by chains of adjoint commutators. The two actions
occur at opposite ends of a spin segment. Commute every spin
action between them past one end, using
$$
                  \rho(X)\rho(Y)=\rho(Y)\rho(X)+\rho([X,Y])
$$
on polarized labels, with the ordered ghost coefficients restored.
A commutator inserts one label on the index lines of the adjoint
slot. The other summand leaves the action outside the two ends.
Use the transpose of the whole spin segment to put outside
multiplications on the left if needed.

There are exactly two index lines between the remaining actions:
expand the trace with its two slots removed and distribute each
adjoint commutator to either line. The skew metric permits reversal,
with no additional splitting. In the Clifford product of the two
actions, four exterior ends leave both lines as paths. A single
contraction closes one line or joins the lines into one path.
Two contractions give at most two cycles. Empty paths vanish and
empty closed lines count only as dimension factors. In particular
the contribution of these lines to $R$ is at most four and at
most their number of letters. Equality with their number of
letters requires each path to have one letter and each nonempty
cycle two. This argument also gives the preceding bounds for a
general single chain, allowing arbitrary length on the two lines.

Let $g$ count ordinary skew actions, and $e$ those remaining on
the outside in a given summand. Then
$$
             R\le2a_0+\min(4,j+g-e)+e\le14+g.                    \tag{2}
$$
Each outside action raises $R$ by at most one. At $R=18$,
$g=4$, there is no loss in (2) and $e\ge j$. At $R=17$ either
$g=3$ with no loss, or $g=4$ with a loss of one. In both cases
$e\ge j-1$. A loss of one in the outside multiplications can
only be the part of a spin action preserving $R$. This is the
infinitesimal skew action on the free ends, up to a scalar.
It acts by derivation on the preceding top multiplications:
commuting it through one such multiplication produces the top
multiplication by the commutator of their two letters. A
contraction joining different paths loses two and cannot occur.

At $m=6$ there must be four outside actions and two open lines.
For $j=4$ both lines need odd length by skew transpose of the
symmetric products, hence one retains a symmetric triple,
excluded since $h\ge4$. For $j=2$ both lines are singletons.
These statements concern the symmetric tensor before distributing
any derivatives on the whole expression. The latter preserve
the symmetry on polarized matrix labels.

## The momentum factors

The [simplex determinant](../oriented.md#the-simplex-identity)
is alternating in the momenta of the five ordinary sites.
For a mixed mark these include one spinor momentum
$r_2=\zeta-\frac12\sum p$, the sum over all nonspinor labels.
In the determinant its total-momentum term cannot differentiate
another ordinary site, by alternation. For the skew mark the
factor on the two spinors is $r_1\wedge r_2=(r_1+r_2)\wedge\zeta$.

At $R\ge17$ there can be just one transport site, only in a
mixed row at $R=17$. Integrate its position around the unit
circle, fixing the positions of the other sites and placing
the mark at zero. This is allowed by summing its positions
among the ordered simplices: its scalar action commutes with the
matrix entries and exchanging sites cancels the two signs of
the determinant and odd coefficients. For a site at $u$ with
momentum $p$, its contribution to the zero-mean current at $t$
is $p(\mathbf1_{t>u}+u-1)$. The self term pairs to zero against
the transport polarization by divergence freedom. For every
other site the integral of this kernel over $t$ is zero.
The incoming or outgoing current at the mark depends on $t$
only by $t p_X$ plus a constant, where $p_X$ is the transport
momentum. Thus an order-zero mark gives zero. An order-one mark
retains its derivative on $p_X$ times a single linear momentum
from the transport. Indeed
$$
          \int_0^1 t(\mathbf1_{t>u}+u-1)\,dt=u(1-u)/2 .
$$

Consequently in every surviving mixed term at the top two values
of $R$ there is at most one extra linear momentum besides the
ordinary determinant that can differentiate an ordinary skew
letter or a spinor. In particular $l\le2$. At $l=2$ all ordinary
skew sites are first jets and at least one $\zeta$ is a determinant
slot. At $l=1$ a derivative on an ordinary skew letter likewise
requires $\zeta$ in the determinant. In the skew row at $R=17$,
$l=0$ is impossible and $l=2$ has the same determinant property.
The same order bound holds at $m=6$ since all four actions there
are skew.

## Removing R equal to eighteen

By transpose $S_{18}$ has $l=1$. At this order $O_i=C_i$.
At most one ordinary outside action is differentiated. The
undifferentiated ones give actual $C_i$ factors. In particular
there is at least one. If the number $x$ of these factors in
the centered basis is one, exactly one of two outside actions
was differentiated. The other direction alternates with the
determinant $\zeta$. Replacing its $C_i$ by $\zeta_i$ therefore
gives zero, including when the remaining paths were expressed
in the centered basis.

Closure gives $D S_{18}=0$. This is true in full grades also
with the cutoff: an omitted wedge from $m=6,l=1$ would have
at least six first-jet singletons in five directions. Set
$V_{17}=H S_{18}$. The homotopy gives
$$
             D V_{17}=S_{18},\qquad \pi_{11}B V_{17}=0 .
$$
Indeed every surviving summand of $V_{17}$ still has an $O_i$
factor, so the [saturated contact](spin-centered.md#two-occurrences-of-the-same-operators)
kills it. Its bare Clifford count is at most five: the
triangular basis change can only replace open paths by caps,
and the reverse step removes one exterior generator.

## The constant part at R equal to seventeen

Write $P_{17}=(S-d_S V_{17})_{17}$. It is $D$-closed in full
grades since $m$ is odd and at most five. The only obstruction
to the same reverse step is its centered component $x=l=0$.
We show that this component has just one open path, of type
$$
              A_{ij}\qquad\text{or}\qquad [F_i,A_{jk}]
             \quad\text{with zero full symmetrization in }i,j,k
             \text{ on the coefficient}.                         \tag{3}
$$

First consider $S_{17}$. At $l=2$ the change from $C_i$ to
$O_i$ can replace just one factor by
$C_{ijk}\partial_{\zeta_j}\partial_{\zeta_k}/24$, with the
subtraction sign for the inverse change. If just one outside
first jet remains, this replacement vanishes since its direction
alternates with a determinant $\zeta$ and $C_{ijk}$ is symmetric.
If more remain at least one $O_i$ survives. A commutator of
two ordinary first jets is zero here: the bracket on odd jets
is symmetric while their directions alternate. A single loss
acting on an existing path cannot consume the last outside
action. In fact a loss in the outside actions requires $g=4$,
$e\ge j$, and for $e=2$ the two lines already give four units
of $R$, necessarily two closed cycles.

At $l=0$ there is at most one differentiated outside action.
With no outside loss a constant term requires just one outside
action, differentiated. Then $j=2$ and both lines must give
four units and so are closed. This gives the first type in
(3). With a loss on a path at least three outside actions were
needed by the same count, leaving a first jet. With a commutator
of two outside actions one of them must be differentiated, by
alternation. For a constant term there are exactly two outside
actions, again leaving two closed cycles. Their commutator gives
the second type of (3) by alternation of the two ordinary
directions. These statements use the top products $C_i$ on the
remaining matching, so a closure of a singleton is included
throughout.

Next consider the part of $d_S V_{17}$ preserving $R$.
In centered coordinates $V_{17}$ is quadratic in $\zeta$
with at least one $O_i$. The shift between the two bases
can alter only one factor. At fixed $R$ the gauge action lowering
order by two is a commutator with $\rho(A_{jk})$, by adding
the two even shifts on opposite sides with opposite signs.
It acts by derivation on the top products. For transport the
order-two drop takes two momentum derivatives of the quadratic
symbol and one coefficient derivative, paired with
$\partial_j\partial_k X^b$. Indeed in the Weyl commutator with
$X^b\zeta_b$ the third-order term needs one momentum derivative
on that linear symbol and two on the quadratic one. The scalar
divergence is zero. No other term can drop order two.
Thus for two or more $O_i$ factors at least one remains, also
when converting back after the order-preserving operations.

A single $O_i$ in the primitive came from two in $S_{18}$.
All its other factors are closed: the two lines were saturated,
and at $l=1$ there is at most one higher jet in all active
letters. A non-first-jet open singleton cannot occur alone
besides two exterior generators by parity. Its primitive is
therefore a sum of terms
$$
                u^{i;jk} O_i\,\zeta_j\zeta_k,
                      \qquad u^{(i;jk)}=0 .
$$
The parentheses denote full symmetrization, zero by the
alternation of the two generators before the reverse operation.
The basis shift on this expression is zero. Order-preserving
gauge splitting acts only on the spectators. Order-preserving
transport acts on the first jet and momenta by the common
Jacobian, preserving the vanishing symmetrization, and otherwise
on the spectators. The order-two drops give precisely $A_{ib}$
or $[F_i,A_{jk}]$ as in (3).

## Testing the two open types

Subtract $d_S H P_{17}$ and write $N_{17}$ for the remaining
term of $R=17$. It equals the constant component just tested,
by $D$-closure and the homotopy. Project the closed equation
in degree twenty-eight at $R=17$ to $x=l=0$. Every contribution
from $R=16$ is in the image of $D$ and disappears. At the
lowest vector number with $N_{17}\ne0$ only positive gauge
splitting remains on $N_{17}$. On its paths the two tests are
$$
           A_{ij}\longmapsto [F_i,F_j],\qquad
           [F_i,A_{jk}]\longmapsto -[F_i,[F_j,F_k]] .
$$
They follow by differentiating $d_g A=A^2$. The first map is
injective. In the second, expand the odd bracket in the free
associative words. For a tensor symmetric in the last two
directions the coefficient on an ordered word is, up to the
common factor, the difference between that tensor and its cyclic
rotation. Its kernel is exactly the fully symmetric tensors.
Thus the second map is injective on the indicated complement
in (3). The ranks in five directions are $15$ and $75-35=40$.

Splitting a spectator cycle cannot produce either of these
open words. The tests are on open Lie degree one and the
remaining exclusions act only on spectator coefficients there:
a length-three intact symmetric matrix in a path of length
three has Lie degree three. The tests also contain no singleton
path of a first jet. This proves $N_{17}=0$ by ascending vector
number through the cutoff. Hence $V_{16}=H P_{17}$ removes the
whole level and its contact vanishes by $R\le16$.

## Lower levels and the inhomogeneous equation

The remaining source has $R\le16$. Terms introduced from the
two reverse steps have $m\le5$ there, since $V_{16}$ has at
most four paths and only a wedge could increase the path count.
The only extra case beyond the [deficit proof](spin-deficit.md)
is $m=6,R=16$ from the table. It has $l=1$ by transpose and
$L\ge17$, with at least five first-jet singletons as above.
The next wedge is zero. Its reverse has $m=5,l=2$ and the
only term of its differential with $m=6$ still visible is
the leading wedge already subtracted. Thus the same finite
descent works with the cutoff, proving (1).

For a combined equation $d_S K_2+A+S=0$, the test is
$d_S S=-d_S A$ in the indicated quotient. Equivalently, on the
source space of (1) take a linear section $P$ of $d_S$ on its
image at the fixed weight. Then
$$
                    S=P(d_S S)+d_S V,\qquad \pi_{11}B V=0 .
$$
This retains the inhomogeneous term $P(-d_S A)$ when it is
nonzero. In particular the [full source](second-source.md)
still requires its four-to-two lift or an independent calculation
of its contribution.

Run `python3 -IB spin-two-marks.py | cmp - spin-two-marks.log`
for the cut bounds, phase identity, two symbol tests and
positive-gauge ranks.
