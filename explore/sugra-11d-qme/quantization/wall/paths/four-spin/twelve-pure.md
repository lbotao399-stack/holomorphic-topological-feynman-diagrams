# Ten cycles before the twelfth projection

Use the [matched lifts](matching.md) with the
[reduced ninth coefficients](six-reduced.md), the [full tenth
pair](high-ten.md) and its [fifth and sixth rows](ten-six.md).
Write $H$ for the ninth input, $J=(J_0,J_2)$ for the tenth pair,
$K_0$ for the pure eleventh lift, $T,T_2,T_3$ for the wall derivatives,
and $B$ for the two-to-zero hexagon. Let $h$ count vector arguments,
$q$ skew letters, $a$ closed nonempty cycles and $2m$ Clifford ends.
Use $D,C_4$ for the two old currents. Write $\pi_j$ for precisely
$j$ cyclic Lie-degree-two factors. The following choice has
$$
 \begin{aligned}
 dK_0&=-V,\qquad V=T^{[0]}J+T_2^{[0]}H &&(h\le7),\\
 \pi_j V&=0 &&(j\ge10,\ h\le7),\\
 \pi_{12}\big(T^{[0]}(K_0,0)+T_2^{[0]}J+T_3^{[0]}H\big)&=0
                                                      &&(h\le5).
 \end{aligned}
$$
The change at eleven includes a closed bulk adjustment. All
boundaries on the actual inputs use the [simultaneous changes](../../twelve.md#the-actual-identity-and-simultaneous-changes).
The term $BK_2$ still requires the two-spinor equation.

## A gauge test with one more letter

In formal spinor cochains use the nonnegative difference
$$
                           q-(2a+m).
$$
Each closed cycle costs its length minus two, each open path its
length minus one. At fixed $h$ write $d_g$ for positive gauge
splitting including the abelian spinor action. The filtration by
this difference is preserved. Splitting one skew jet increases
it by one. In the differentiated spinor action a new gauge letter
can give an additional singleton, act at an old end, close a path,
or join two paths. Only adding a singleton and closing one path
can preserve the difference.

Suppose $q$ is odd and $d_g U$ has difference at least two.
A gauge boundary then removes the entire part of $U$ of
difference zero. Work in all Clifford grades, with the first
spinor momentum eliminated. At difference zero the paths are
singletons with **arbitrary** positive jet orders, and the cycles
have length two. At difference one project onto one open path of
length two, discarding the term with a cycle of length three.
This is a quotient for the preserving differential. Closing that
one longer path gives a length-three cycle.

On each of these two spaces filter first by increasing cycle count,
so closure drops out. Next use relative spinor order. In order
decrease one the differential is the [singleton insertion](../spin-reduction.md#removing-the-spinor-derivatives)
$x_i\partial_{\zeta_i}$ with its nonzero spin coefficient. Here
$x_i$ represents the new first jet and $\zeta_i$ the spin momentum
in direction $i$. All higher jet singletons, length-two cycles and
the selected longer path are spectators. Replacing a first jet by
its momentum contracts every positive combined degree. All survivors
have order zero and no first jet **singleton**. They already have
zero preserving differential, including closure. Thus these
representatives give the associated gauge cohomology and lift
through both filtrations. In particular one may put the
difference-zero term of $U$ in these representatives.

The next equation projected on the longer open path requires the
splitting of the remaining singletons to vanish there. Indeed
there is no positive spin action on order zero. Splitting a
length-two cycle does not enter that projection. Each higher
singleton splits injectively into a length-two path. On a
homogeneous polynomial jet of degree $d\ge2$ this is the
positive coproduct, whose bidegree $(1,d-1)$ recovers the jet
by multiplication and division by $d$. The two orders of
the skew commutator give the same sign after reversal of the
path and permutation of the odd letters. This is also injectivity
off degree one in the [open calculation](../README.md#the-open-paths).
The resulting path can contain first jets internally. Neither
they nor the other higher singletons are removed by the preceding
contraction. On a product apply the left inverse on the unique
longer path and multiply it back in its original graded position.
This gives the number of singleton factors, positive at odd $q$.
The projected splitting is therefore injective. This proves the
test. One may project all primitives to negative formal transpose
afterwards since transpose preserves the difference.

## The two-spinor coefficient at seven

Use $P,Z,C$ for the ninth pure, two- and four-spinor coefficients
and the primes for subtraction of the old spin metrics. In the
[notation of the sixth row](ten-six.md#the-gauge-equation-at-six),
$$
                J_2(6)=J_0(6)^{(1)}-U_2(C'(6)).
$$
Here $U_2$ is the two-spinor tangent primitive with the old
currents held fixed. At seven we use a primitive only for the
following two parts of the ninth coefficient, with arbitrary
old derivatives. In the notation $B_j=[Q,F^j]_{j+1}$,
$E_j=[Q,Q,F^j]_{j+2}$ for symmetrized entries,
$Q=[\Psi,\Psi]/2$ and $F=\partial A$, they are
$$
 \begin{array}{c|ccc}
  &6&7&8\\\hline
  5\ D&E_2&B_3&C_4\\
  4\ D&E_4&B_5&0 .
 \end{array}
$$
Take the complete [tangent identity](seven-cartan.md#the-tangent-primitive)
and [quintuple identity](seven-rest.md#four-old-two-forms) on their
coefficient forms before restoring the old currents. Denote their
sum by $\Phi$ and the tangent primitive by $U=(U_0,U_2)$, retaining
every vector placement. Put the actual old jets back afterwards.
In particular the vector differential on the six-vector coefficient
uses the seven-vector row of $\Phi$.

We claim that $d_g(J_2(7)+U_2(7))$ has difference at least two,
at $q=16$. The following checks are on the actual word lengths in
the formal calculation.

* Put the eight-cycle and higher components of $J_0$ in their
  [current representatives](ten-pure.md#the-coupled-cut), with the
  metric parts removed. They vanish at seven by odd skew count.
  $U_0(7)$ has at most five old cycles and two additional cycles
  by the double cut of a single marked trace. The variation
  $\beta$ of either pure term consequently has
  $2a+m\le2\cdot7-1=13$.
* In the transport of $J_2(6)+U_2(6)$ the spin metric keeps a
  fourth trace. The remaining two marks are $E_2 C_4$ and
  $B_3B_3$ on three old two-forms. In their primitives the
  [two-label bound](two-mark.md#two-spinor-term-of-the-primitive)
  gives $2a+m\le2\cdot3+2+4=12$ on a mixed block with two odd
  labels. A skew derivative retaining the whole external bracket
  has at most two additional closed cycles and one path.
  An intact fourth trace itself costs two.
* The tangent identity cancels the first loops on the explicit
  letters of $\Phi$. Its variation of the initial wheel at
  two spinors is the contraction of one bracket slot against
  the tree vector times a first jet. On the six-vector
  marks this is the [extra tree](seven-cartan.md#the-extra-tree)
  with a full triple or quintuple. On a seven-vector triple
  the metric variation retains a fourth trace. The corresponding
  six-form contraction for a quintuple vanishes. A first tree
  on $P_8$ keeps a fourth trace. The lowering tree on $Z'_7$
  is at six, and its other vector counts are at least eight.
* In the [old cuts](seven-old.md#loop-cuts-on-old-arguments)
  at seven an old skew or spin metric can be hit. A four-spinor
  input at seven is the metric replacement of $Z'_7$, so the two
  spin cuts leave its odd matrix intact. A two-spinor mark with
  a cut on a spinor and on an old skew letter also retains
  the odd matrix. It is one block of length at least three.
  The same is true for the remaining single marks with fourth
  traces whenever all cuts are away from the odd path. Such
  an intact skew block costs at least two, including when it
  closes against another letter. It cannot close by itself.
  With a skew cut on the odd matrix and one on an old current,
  the two traces, one containing the spinor bracket, join to
  one path. The number of spectator cycles is then at most
  four. Two cuts on the matrix retain any old fourth trace,
  and for no fourth trace they are included in $\Phi$.
  Spin metric completion of a pure tangent term with at most
  seven cycles has $2a+m\le12$.

These are all the terms of the [full pair equation](high-ten.md)
at seven. Apply the gauge test to $J_2(7)+U_2(7)$ at $q=15$.
After its simultaneous boundary the spinor loop on the sum has
at most $\lfloor(14+5)/2\rfloor=9$ cycles.

In fact $BU_2$ has at most nine cycles separately on the two
displayed rows through seven. The mixed block on $E_j$ and the
skew block on $B_{j+1}$ have one symmetric trace with two
active slots. Apply the [four-cycle calculation](two-fourths-source.md#a-symmetric-trace-between-two-slots)
with $j=2,4$ before restoring at most five old currents.
For the skew derivative on $E_j$ leaving the whole bracket,
the two lines of the skew loop form at most two traces,
one containing that bracket. There is at most one extra
closed cycle and one spin matrix. The latter adds at most
three under $B$. For $U_2(6)$ on the remaining marks the
bounds in the second bullet suffice, including one additional
transport. Hence $BJ_2(6)$ and $BJ_2(7)$ have fewer than ten
cycles, apart from terms retaining a fourth trace that cannot
reach ten at $q_{\rm out}\le21$.

## The pure adjustment

On $H$, $T_2^{[0]}$ has at most nine cycles in this range by the
[direct second contact](ten-pure.md#direct-contact).
For $J_0$ through eight the tree reaches ten only at six with
one fourth trace and seven metric currents. The skew loop cannot
reach ten. On a fifth-row mark with $b$ triples, $c$ quintuples
and $s,r$ old $D,C_4$, a spin loop adding $v$ vectors gives at most
$$
                  s+r+\lfloor(b+c+5-v)/2\rfloor .
$$
The [count](twelve-pure.log) reaches ten only on a single
triple with seven two-forms, $v=0$. The
[circle determinant](README.md#the-first-spinor-loop) then pairs
the path with one first jet in a symmetric fourth trace and
the four other first jets in two pairs. Hence $V$ vanishes
below five and its entire ten-cycle term is at five, one
fourth trace with nine metric currents. In particular the
higher pure metric projections of $K_0$ are closed.

For $j=10,11,12,13$ remove the closed part in $j$ metric slots
by the [inverse substitution](../../full-seven.md#a-closed-change-of-the-bulk-input)
and a simultaneous wall boundary. The last vector count is
$26-2j$ and the last outgoing one $27-2j\le7$. For $i$
gravitational replacements the vector count, form count and
auxiliary power are
$$
       h=26-2j+2i,\qquad w=j-i,\qquad m_{\rm bulk}=23-j+i .
$$
Thus the common power after substitution is $23$. Complete
the changed terms also on the spinors, recompute the twelfth
wall and interior coefficients, then take the one- and
three-vector corrections there. At eleven the change has
zero transport differential. It does not change any earlier
interior equation.

Use the [cyclic gauge comparison](../../current.md#relative-colour-calculation)
on the other terms of $K_0$ with at least ten cycles. The only
source at ten belongs to the current subcomplex, so one may
first quotient by that subcomplex and then subtract a full
boundary. For $2s+4r=26-h$ and $s+r\ge10$, $r\ge1$, the
[Darboux test](../spin-nine/contact.md#pure-currents)
at $h=0$ has maxima $0,4,3$ against $10,9,8$. At $h=2$ the
one-fourth-trace term is closed and the
[integrated contraction](../marked-scaling.md#integrated-assertion)
applies at weight $55+5h$ with ten two-forms. The remaining
$(h,s,r)$ are $(2,8,2),(4,9,1)$. A tree keeps a fourth trace
and the skew loop can give at most eleven cycles. The bracket
variation of $K_0$ with fewer than ten cycles has
$2a+m+l\le17$ after transferring derivatives off the whole
bracket, where $l$ is relative spinor order. At ten cycles
only the last single fourth trace can vary without retaining
another. It gives one undifferentiated exterior triple with
nine two-forms.

Finally $T_2^{[0]}J$ through five retains a fourth trace on
pure input, since the theta on that input has too many vectors.
On $J_2(5)$ only the theta can occur. A bivalent mark gives
at most $s+\lfloor(b+c+7)/2\rfloor$ if $r=0$. For a
trivalent mark use the [same-cut bounds](ten-pure.md#direct-contact),
now with the [fifth row](ten-six.md). The maximum is eleven,
including the cut on one of three exterior triples. No higher
spinor count can enter. For $T_3^{[0]}H$ the
[vector and spinor bounds](../../twelve.md#vector-counts-and-internal-spinors)
would require lowering $P_8$ by three, $Z_7$ by two or
$C'(6)$ by one. Two lost vectors in the spinor case require
a mixed one-loop graph with an open spin cycle. Four spinors
require all three loops on the wall and no vector loss. This
proves the last pure assertion.

~~~sh
python3 -IB twelve-pure.py | cmp - twelve-pure.log
~~~
