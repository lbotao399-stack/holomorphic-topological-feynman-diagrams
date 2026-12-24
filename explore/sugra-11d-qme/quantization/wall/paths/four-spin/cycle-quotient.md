# The two-mark source in the eleven-cycle equation

Use the [matched solution](matching.md) after the [lower](mark-removal.md)
and [higher](high-mark.md) changes at nine, including their changes
at ten through twelve. In the [two-spinor source](second-source.md)
let $H$ denote just the row
$$
   (P_8,Z'_7,C'(6))=(C_4^2,B_3 C_4,E_2 C_4\ \text{and}\ B_3 B_3)
$$
with three old metric currents and the spin metric completions.
Here $C_4,B_3,E_2$ are the symmetric fourth traces with zero, one
and two entries $Q=[\Psi,\Psi]/2$ and the remaining entries
$F=\partial A$. Let $U=(U_0,U_2)$ be the [tenth tangent primitive](seven-rest.md#one-old-fourth-trace)
with these spectator counts. Subscripts on $U$ count spinors.

In the following differential quotient, through seven vectors,
$$
               T_2^{[2]}H=0,\qquad T^{[2]}U=0 .                    \tag{1}
$$
The quotient acts on the **equation** for the eleventh two-spinor
coefficient $K_2$. The functional $\pi_{11}B K_2$ descends to it,
where $B$ is the two-to-zero hexagon and $\pi_{11}$ selects eleven
cycles of Lie degree two. Thus (1) needs no closure of either term
alone. It strengthens the [contact on the source](two-fourths-spin.md)
for this row.

## The quotient

In the [formal paths](../clifford.md) use $h$ vectors, $q$ skew
letters, total cochain degree $n=h+q+2$, $a$ nonempty cycles,
$m$ open paths and relative spinor order $l$. Put
$$
                 R=2a+m,\qquad L=R+l,\qquad f=m-l .
$$
Discard the span of the following terms.

* $n-2-R\ge9$, or $L<17$, or $f\ge7$.
* A closed trace of cyclic Lie degree at least four.
* An open path of Lie degree at least three at $L=17$.
* At $h\ge4$, an intact matrix anywhere in a cycle or path
  which is a symmetric product of an odd number at least three
  of skew Lie words. Symmetrize the matrix as a whole on
  polarized labels before restoring the graded signs.

For the abelian-spinor differential $d_S$, gauge splitting and
vector action keep $R$ fixed. A positive gauge action on the
spinors lowers $l$ by at least one. It inserts a path, acts on
an end, closes a path or joins two paths. The changes in $R$
are $1,0,1,-1$ respectively. Consequently $n-2-R$ never decreases.
The [other two filtrations](../spin-reduction.md#the-two-filtrations)
are preserved as well. At $L=17$ only insertion or same-path
closure can preserve this level in a positive action on spinors.
Closing a symmetric path of Lie degree $j$ gives cyclic degree
$j+1$ by cyclicity. A gauge splitting substitutes a Lie word
in a slot. Transport and total derivatives preserve an intact
block by the product rule. End operations can reverse the block
but preserve it by skew transposition. Negative formal transpose
can lower $l$ and keeps $a,m,h$ fixed. These arguments apply to
the span, with no complement chosen.

In degree twenty-six the first bound discards $R\le15$.
In degree twenty-seven it discards $R\le16$, retaining the
gauge splitting test on $R=17$. A fixed cutoff on $R$ in
all degrees would fail the insertion test. With $v$ extra
vectors the [scalar trace bound](../spin-contact.md#projection-to-nine-degree-two-factors)
on $B K_2$ is
$$
          2\,\#\mathrm{cycles}\le R+5-v,\qquad m\le5-v .
$$
At $L=17$ equality requires $v=l=0$, with every open path
paired to one skew letter. Higher open Lie degree therefore
gives higher cyclic degree. An intact matrix at $h\ge4$
leaves at most $29-h-v-2\le23$ labels after compression and
is killed by the [short trace test](two-fourths.md#a-short-trace-test).
This proves descent of the functional on degree twenty-six.

The bracket substitution $\beta$ on a pure coefficient with
$b$ cycles has $R=L=2b-1$ after integration by parts off the
whole $Q$. Thus through eight cycles its image vanishes. At
nine cycles it vanishes if any cycle has Lie degree at least
four. Indeed if that cycle is varied, the adjoints in the varied
word can be transferred to the remaining slots by invariance.
They act by derivations on their symmetric product, leaving
an open path of Lie degree at least three at $L=17$.

## Bounds on the cuts

The [direct second contact](two-fourths-spin.md#the-direct-term)
leaves a fourth trace or a symmetric triple, except for three
skew cuts on $B_3 C_4$. In the exception the whole $Q$ remains
on one path with at most four closed cycles, so $R\le9$.
Every output here has $h\ge5$. In the first contact on $U$
the initial vector count is at least six, so even the tree
lowering it by one permits the short trace test.

For the estimates below a spin segment has two endpoint
actions joined through the adjoint indices of a cut trace.
If $j$ skew letters remain in the trace and $g$ ordinary skew
actions occur along the marked wheel, their contribution is
at most
$$
                 \min(4,j+g-e)+e\le \min(4+g,j+g),                 \tag{2}
$$
where $e$ actions remain outside the two endpoints in the
following expansion. Commute the intervening spin actions past
one endpoint by the representation identity. Each commutator
enters the adjoint string. Expand each adjoint commutator on
the two index lines of the cut trace. The two endpoint actions
now leave at most two open paths, or one path and at most one
cycle, or at most two cycles, according to the number of
Clifford contractions. Empty paths vanish and empty cycles
give dimensions. Each nonempty cycle needs two letters,
each path one. Each outside spin action raises $R$ by at most
one. This proves (2) also with unrestricted word lengths on
the two lines. If the endpoints instead are attached to two
independent skew labels, count those labels once each, giving
at most $2+g$.

Use the [primitive blocks](two-mark.md#two-spinor-term-of-the-primitive)
and include their [spin metric partners](two-fourths-source.md#substitution).
Each surviving case below has $R\le16$.

* If $U_0$ retains $C_4$, both cuts must hit it. There are at
  most $3+2=5$ other cycles. The two ordinary spinors leave
  $g\le3$ and $j=2$ in (2), giving $R\le15$. Without $C_4$
  the two symmetric triples are on a single chain. Both must
  be cut, giving $R\le 2\cdot3+4+3=13$ by (2). A tree preserves
  any intact fourth trace or triple.
* For $U_2$ with $C_4$ both cuts must again hit it. This
  purely skew loop replaces it by at most two cycles. On the
  scalar spin metric or on a whole $Q$ there were at most
  five cycles including $C_4$, hence $R\le2\cdot6+1=13$.
  On the mixed or skew block the remaining fourth-trace tensor
  has $j=2$, $g\le4$ from the first wheel. Equation (2) gives
  $R\le2(3+2)+2+4=16$.
* The mixed and skew blocks with two triple labels require the
  [crossed cut](two-fourths-spin.md#a-bound-on-the-crossed-block-itself).
  The first wheel uses two labels and at most four ordinary
  skew actions. Reconnecting their cuts can split at most
  one path or cycle, giving $R\le2\cdot3+6+2=14$.
  The scalar spin metric partner of the single chain in
  $U_0$ has just two old currents besides that chain. The
  same two skew cuts add at most one cycle.
* On a whole $Q$ without $C_4$ there are at most five cycles
  and one path. A tree adds at most two cycles and two skew
  cuts add at most one, so $R\le15$. When the path is the
  whole triple of $B_3$, only a mixed cut on that triple can
  remain. It has $j=2$, $g\le4$ and at most five spectator
  cycles, giving $R\le16$.
* Otherwise the whole $Q$ is on a single chain with at most
  three cycles. A mixed cut on the chain uses (2) with
  $g\le4$, giving $R\le14$. A mixed cut on a spectator
  loses one cycle and uses at most six labels, counting the
  two skew matrices of the path and the cut spectator.
  Two spinor cuts leave one matrix on the original $Q$
  and at most three ordinary skew actions. The two new
  spin endpoints are joined by the adjoint string. Commuting
  through one endpoint as in (2) gives at most $4+1+3$
  besides the three cycles.

All bounds allow arbitrary derivatives on the whole factors.
This proves (1).

## The inhomogeneous equation

Write $J$ for the tenth pair, $H_9$ for the ninth coefficient,
$K_0$ for the pure eleventh lift and $W$ for a prospective lift
of $G(H_{10}^{[4]})$ with the [required differential and contact](second-source.md).
On any full solution the reduced equation reads
$$
      d_S K_2+\beta K_0+T^{[2]}(J+U)+T_2^{[2]}(H_9-H)+W=0 .
$$
Indeed the omitted difference is exactly (1) with the sign
$T_2^{[2]}H-T^{[2]}U$. The compensating pure contacts are
unchanged as in the [third-contact identity](two-fourths.md#the-tenth-primitive).
The quotient is on formal cochains and does not commute with
evaluation at finite rank in general. This argument does not
lift $W$, correct an evaluation-kernel error, or imply that
a solution of the reduced equation lifts to a full solution.

Run `python3 -IB cycle-quotient.py | cmp - cycle-quotient.log` for
the degree, contact and cut bounds.
