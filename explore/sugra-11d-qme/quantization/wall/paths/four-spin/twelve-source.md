# The twelfth metric projection with a six-spinor source

Use the [pure adjustment](twelve-pure.md), the
[simultaneous equations](simultaneous-seven.md) and their corrections
through six. Let $K_0,K_2$ be the pure and two-spinor eleventh terms,
$J_0,J_2$ the tenth pair and $H$ the ninth insertion. On the
[common lower choice](matching.md) write
$$
       W=T^{[0]}(K_0,K_2)+T_2^{[0]}(J_0,J_2)+T_3^{[0]}H.
$$
Let $h$ count vector arguments and $\pi_j$ retain exactly $j$
cyclic Lie-degree-two factors. We prove
$$
                          [\pi_{12}W]=0\qquad(h\le5).
$$
The calculation keeps the full relative momenta in the six-spinor
source. It uses no outgoing equation at eight. The other projection
at eleven metric factors needs a separate calculation.

## How early the ordered four-spinor term can start

Write $A$ for the tree replacing one vector by two pure metric
currents, $R,G,B$ for the successive spinor hexagons reducing six
spinors to four, four to two and two to zero, and $d_S$ for the
abelian-spinor differential including transport. The
[reduced ninth terms](six-reduced.md) and [six-spinor
representatives](six-transport.md) have $C'(6)$ and $Y'_5$ as
their first four- and six-spinor terms. Write
$$
                        Z=J_2(5),\qquad C=A C'(6),\qquad Y=Y'_5 .
$$
The four-spinor source at ten begins at five, with
$\beta Z+C+R_0Y$ where $\beta$ inserts the spinor bracket and the
subscript on a loop counts additional vectors.

One can take the ordered four-spinor term to start at **three**.
Here is the cutoff argument. Before moving poles use the signed
principal parts of the complete source and the rational
corrections of the [contact comparison](contact-match.md).
The exceptional seventh tree $A B_\Delta$ of that comparison can
be left out at this step. It is a zero-evaluation gauge cocycle
at the last count, so can be restored in the seventh error.
The original source before the moves is closed through seven
by the [ordinary identity](ten-principal.md#restoring-the-metric-terms)
and the differential of $RY'$. The signed choice of the
[comparison cone](ten-cone.md#lifting-the-comparison) thus gives
a preimage through six with its actual boundary change. Use
that boundary change on the wall, keeping its higher partners.

Through four the shifted preimage is homogeneous. At each of the
first four counts $h=0,1,2,3$ take its gauge class. The next
equation makes it transport closed, so the [signed transport
vanishing](eleven-free.md#through-two-vectors), including the
[third count](eleven-free.md#three-through-five-vectors), removes
it by a transport primitive lifted to a gauge cocycle and then
a gauge boundary at $h$. Make these full changes also on the
evaluated insertion. The preimage now starts at four.
The rational changes of the source begin at five and the move
of its preimage begins at four. In the [constrained
comparison](constrained.md#through-six) the seventh obstruction
is first corrected at six. The remaining [local descent](ten-grade.md#local-primitive-and-the-paired-residue)
at the first possible count four may require a transport
primitive at three. In these local high grades torsion would
need at least nineteen letters at the count being removed.
At four the count is seventeen and thereafter it decreases.
Thus each transport primitive can be lifted on the
[order-zero first jets](source-grade.md#the-primitive-at-five)
and whole old currents, with full gauge differential zero.
No lower rational coefficient is created when restarting at
the next grade. The principal parts of the change at three
are retained. The subsequent adjustments of the constrained
preimage at six leave the lower equations unchanged.

Use the [two separate cutoffs](eleven-paired.md#a-primitive-with-independent-coefficients)
on the ordered pairs. If $2m_i$ is the exterior degree on pair
$i$ and $u_i$ the relative order holding its total momentum
fixed, discard a term when either $m_i-u_i\ge6$. This gives
a differential quotient. For a low rational section the
[residue count](ten-grade.md#local-primitive-and-the-paired-residue)
on one pair gives $17-g_i+2u_i$ ends with $g_i\le6$. Even
degree then forces the discarded inequality. Thus principal
parts followed by the finite residue give the ordered equation
already before the next contact.

Write $F_i$ for these ordered four-spinor terms at $i$ vectors,
$d_g$ for their abelian-spinor gauge differential and $\nabla$
for the differential on the remaining operator coefficients
under vector transport. Through five the equations are
$$
       d_g F_3=0,\qquad
       \nabla F_3=-d_g F_4,\qquad
       \nabla F_4=-d_g F_5-\widehat{\beta Z+C+R_0Y}.              \tag{1}
$$
The hat takes the original principal parts and the low-pole
move followed by the ordered residue. The
[contact correction](contact-match.md#moving-the-pole) to
$G(F)$ starts at six. In particular (1) uses the original
six-spinor contribution with its actual sign.

## Independent operators

First take $Z,C,Y$ as independent scalar-output differential
operators on the following labelled factors. All old $D,C_4$
are closed currents, and products of open marks use the
[original symmetric trace conventions](five-source.md).
Take unrestricted jets of the operator coefficients.

* In $Z$ use the [fifth-row list](ten-six.md), with the old
  current slots and the exterior tensors on one spinor pair.
  No derivative on a path or on that pair is needed.
* In $C$ use $E_2 D^7,E_4 D^6,E_2 C_4 D^5,B_3 B_3 D^5$.
  Here $E_j$ has two bracket entries and $j$ skew first jets,
  $B_j$ one bracket entry and $j$ skew first jets. Take
  derivatives on whole factors. The two tree currents are
  among the old $D$ slots.
* In $Y$ use the [actual five-vector rows](six-transport.md)
  with three bracket entries or $E_2 B_3$. In particular a
  derivative on either of the latter two factors is unrestricted.

Assign these fields count five. Use ordinary transport of each
operator on its arguments, including the vector action on their
jets. Each resulting integrated insertion is $d_S$-closed.
For instance the action on the two spinors of a bracket is
the commutator on the bracket, and the action on first jets
is simultaneous skew substitution. The gauge variations cancel
before differentiating the whole invariant expression. At a
multi-path mark take the equivariant Clifford product of the
exterior words. Products and their derivatives use the same
argument. Restoring the actual coefficient operators can
first violate these closed equations at six.

With all vector placements set
$$
                       \widehat A=\widehat{\beta Z+C+RY}.
$$
The [rational Jacobi insertion](ten-principal.md#the-rational-jacobi-insertion)
on $Z$ has low grade on a pair avoiding the old matrix. It
accounts for $d_S\beta Z$ before passing to the ordered quotient.
Each term on $C$ has a whole bracket pair. Each cut on the
three pairs of $Y$ leaves at least one whole bracket pair.
Thus the [small-pair comparison](finite-pair.md) and the
[exchange of disjoint cuts](six-contact.md#the-source-before-evaluation)
give, on these independent coefficients,
$$
       d_S\widehat A=0,\qquad
       G\widehat A=G(\beta Z)+G(C),\qquad G RY=0 .                \tag{2}
$$
On the left $G$ uses the ordered Dirac trace, on the right
ordinary diagrams with their original Hessian multiplicities.
The second equality is modulo the two-spinor cutoff
$m-l\ge7$, with $2m$ exterior degree and $l$ relative spinor
order. No bound on the momentum between $E_2$ and $B_3$
has been used.

Extend (1) with independent operator fields $F_i$ of assigned
count $i=3,\ldots,9$. Take scalar-output operators on $20-i$
positive skew jets and the three spinors after integrating
off the first one. For $F_3$ take the kernel of $d_g$. As in
the [paired construction](eleven-paired.md#a-primitive-with-independent-coefficients)
use ordered coefficients before applying the adjoints and pair
exchange. These projections on integrated cochains commute
with the differential. The sum of the second pair momenta
together with one momentum on each pair makes the two relative
cutoffs point conditions before the projections. The operator
gauge map is a point map since the undifferentiated first
spinor contributes only to the cancelling constant action.
All operator orders can be finitely bounded. Gauge splitting
preserves total order, nonlinear transport decreases order on
the scalar arguments, and the fixed contacts on $Z,C,Y$ use
only finitely many jets.

Write $\widehat A_j$ for total count $j$, including the
assigned count of the independent coefficient. Impose
$$
        \nabla F_i=-d_g F_{i+1}-\widehat A_{i+1},
         \qquad F_{10}=0,\quad \widehat A_4=0.                     \tag{3}
$$
Here $d_g F_{i+1}$ is an operator on the enlarged list of
arguments. Likewise in $\widehat A_{i+1}$ put **every** skew
and remaining spinor slot into the operator, retaining the
explicit vector sites. Thus the prescribed coefficient
variation has no dynamical skew or spinor input left. There
are at most five new vector sites on $RY$, so (3) covers the
entire source. The first right hand side is gauge closed by
$d_g^2=0$. The differential squares to zero since the mixed
terms cancel by naturality of $d_g$ and
$\nabla\widehat A_j+d_g\widehat A_{j+1}=0$ by (2). This checks
the square also on the terms containing explicit vectors.
Equivalently $d_S\sum F_i=-\widehat A$ on the independent
operators. Only its first three rows have to be matched.
Substitute the actual $F_3,F_4,F_5$ and zero for higher
coefficients at the end. By (1) every discrepancy, including
on a coefficient jet, starts at six.

## A closed two-spinor source

For $a$ closed cycles put $L=2a+m+l$. In the formal two-spinor
complex discard $m-l\ge7$, $L<19$, intact cyclic Lie degrees
at least four, and at exactly nineteen also open Lie degrees
at least three. These are the [last-level exclusions](nine-spin.md#pure-input)
at the new threshold. At equality a projected twelve-cycle
trace requires $l=0$, five new gauge actions and every open
path paired with one new letter. An excluded open Lie degree
$j$ then gives cyclic degree $j+1$. Thus $\pi_{12}B$ is zero
on all exclusions.

Write $T_{\rm loop}^{[2]}Z$ for the two-spinor part of the
first hexagon with the vector placements kept. For $C$ use
$U_2(C)$ of the [tangent calculation](ten-six.md#the-gauge-equation-at-six),
now with all vector placements on the independent operators.
Hold the old currents fixed in the tangent derivatives.
In this quotient take
$$
              S_*=G\Big(\sum_i F_i\Big)
                         +T_{\rm loop}^{[2]} Z-U_2(C).             \tag{4}
$$
Then through six, including the outgoing equation,
$$
                     d_S S_*=0,\qquad \pi_{12} B S_*=0.          \tag{5}
$$

For the first term (2) and (3) give differential
$G(\beta Z)+G(C)$ and the second contact is zero by exchange.
For the second term use the [first differentiated identity](jacobi.md#the-differentiated-identity)
with the independent coefficients fixed and then restore their
transport as in the [operator calculation](../coupled-nine/secondary.md#the-differential-of-the-first-loop).
The Jacobi tensor leaves an undifferentiated external pair,
and its scalar plane sum vanishes in the retained grades.
The term $-G(\beta Z)$ remains. The other bracket is on $BZ$,
with at most nine cycles except for $C_4 D^9$ on the single
triple. At nine the bracket has $L\le17$. On the exception it
retains the fourth trace or gives the excluded single triple
at nineteen. The tree on coefficient transport keeps the
old paths with at most two extra metric currents. Its only
possible level nineteen term is the same excluded triple.
The three-path sector starts with four metric slots and so
has at most $2(4+2)+3=15$. Thus the second differential in
(4) is $-G(\beta Z)$ in the quotient.

For the second contact on this loop, use the [second derivative
identity](../second-contact.md) with the coefficients fixed.
The pure first output has the cycle bound just proved. Its
further tree preserves the fourth trace in the sole ten-cycle
case and its further skew loop has at most eleven cycles. The
direct second contact on $Z$ has at most eleven by the
[fifth-row theta bounds](twelve-pure.md#the-pure-adjustment).
The same counts apply on the coefficient transport variation
when the test operators are held fixed. That variation has
the original number of paths and currents, with their jet
actions, since all arguments are transported. A fourth-spinor
variation cannot enter the pure second contact. This proves
$\pi_{12}B T_{\rm loop}^{[2]} Z=0$.

Finally $d_S U_2(C)=G(C)$ modulo the exclusions. Indeed apply
the [tangent identity](weil-mark.md#the-first-contact-with-both-outputs)
to the closed mark with only two bracket entries. The pure
primitive vanishes. The variation of the initial wheel pairs
one bracket slot against the tree vector times a first jet.
On $E_2$ this gives a single triple with at most nine $D$'s.
On $E_4$ it gives a quintuple with at most eight. On $E_2 C_4$
it retains the fourth trace, and on $B_3B_3$ the
[whole-factor contraction](two-mark.md#the-primitive) produces
one. These statements persist under the original derivatives.
In $B U_2(C)$ the [symmetric-trace bound](two-fourths-source.md#a-symmetric-trace-between-two-slots)
allows at most seven old cycles and four others for the first
mark, with fewer on the next two. For a skew derivative
leaving the whole bracket there is at most one additional
closed cycle beside the path containing that bracket. On
$B_3B_3$ use the [two-label estimate](two-mark.md#two-spinor-term-of-the-primitive)
with five spectators, giving $2a+m\le 2\cdot5+2+4=16$.
This proves (5).

After substitution (4) is the source of the actual formal
eleventh two-spinor equation through five in this quotient.
In detail $\beta K_0$ is excluded by the
[pure calculation](twelve-pure.md#the-pure-adjustment).
A lowering tree on $J_2(5)$ gives the excluded triple or a
lower level or an intact fourth trace. The trees on $J_0(6)$
and its spin metric keep a fourth trace. On the remaining
six-vector term the tree gives
$$
             -A U_2(C'(6))=-U_2(A C'(6))=-U_2(C)
$$
at five with no extra vector site. Indeed the primitive is an
even linear operation on the coefficient. With the coefficient
ordered first, the tree differentiates only the old vector
arguments and the tangent primitive differentiates only
explicit marked slots. The simplex inserts just its own five
momenta, so restoring whole derivatives commutes with the
substitution. The two new currents are frozen exactly like the
old ones. This verifies the minus sign in (4).
$T_2^{[2]}H$ is zero here. A spin cycle in a mixed one-loop
graph is forbidden, and the open theta on four spinors
cannot lower the six-vector count. The other ninth inputs
start with at least seven vectors. The seventh constrained
error and the contact correction beginning at six make no
change in these identifications.

## Projected exactness

Work linearly in the independent coefficients through six
total vectors. Filter first by labels in the order
$F_3,\ldots,F_9$ followed by the three operator types $Z,C,Y$.
The extra terms in (3) use strictly later labels. Take
ordinary transport on the graded pieces. To lift a high
Clifford error in degree twenty-eight use the
[gauge calculation](../spin-reduction.md#the-two-filtrations)
at relative order $l$. With $x,b,c$ singletons, triples and
quintuples, and $s$ metric cycles,
$$
 q=26-h=2s+x+3b+5c,\quad m=x+b+c,\quad
 L\le q+x-b-3c-7\le q-4\le19 .
$$
Indeed $h\ge3$, $x\le5$ and $m\ge7$ requires $b+c\ge2$.
At nineteen the longer paths have already been removed.
This excludes the error in the quotient by the other
exclusions, so one can work without the high cutoff.
Use the [singleton contraction including the last level](nine-spin.md#the-whole-last-level)
on the negative transpose projection. The survivors have
$l=x=0$ and $b+c$ odd. At nineteen there is no survivor and
above it one would need $q\ge L+2\ge22$ in degree twenty-seven.
At $h=3$ one has $q=22$, even, and thereafter $q<22$.
This proves acyclicity in the required degree. Lift through
the finite filtrations to obtain $S_*=d_S K_*$ in the quotient.

By (5) the projected contact $\pi_{12}B K_*$ is closed through
six. The contact only cuts spinor flags and hence commutes
with the coefficient differential with the graded signs.
Integrate off the independent coefficient jet. At each assigned
count $i$ the [cyclic gauge comparison](../../current.md#relative-colour-calculation)
leaves twelve free metric currents and
$29-24-i=5-i$ additional vectors. Thus only $i=3,4,5$ matter,
with the outgoing tests retained. Filter by operator jet
order as in the [independent point test](next-projection.md#a-primitive-whose-contact-is-a-boundary).
On the graded pieces every spatial index of an independent
scalar-output operator is upper, dual to a scalar derivative
or a form slot. These indices cancel the slot weights before
contact. The two contacts $G,B$ on an ordered term supply
determinant exponent two. This is also the exponent for $Z,C$,
since their first loop or tangent derivative supplies one
determinant. For $Y$ the additional $R$ gives exponent three.
The extra differential converts the weights with the same
volume tensor used in each operation.

In the [rank-four calculation](../marked-scaling.md#point-assertion)
the base weight is $10(N+v+u)>0$ for exponent $N$, $v$
vertical ghosts and $u$ vertical upper operator indices. The
constant two-form coordinates are free before linear projection,
and the exceptional locus has codimension three. Hence the point
groups in degrees zero, one and two vanish also on these
linear subquotients. Lifting through the filtrations and
substituting the actual operators gives
$$
                          [\pi_{12} B K_*]=0\qquad(h\le5).
$$

Add $K_*$ to the actual formal $K_2$ only in the calculation
of its class. The resulting equation is homogeneous in the
quotient through five. For the remaining high error at total
degree twenty-seven the [enumeration](twelve-source.log)
above nineteen leaves only
$$
        (h,m,l,x,b,c,s,L)=(0,7,0,5,2,0,7,21).
$$
Its scalar transport group is zero by rank-four contraction
at determinant eleven with three exterior factors. The next
equation is present. Remove the error by a primitive in
$m-l\ge7$, invisible to $B$. The singleton contraction now
leaves only $(h,b,c,s,L)=(1,1,0,10,21)$ in degree twenty-six.
Its transport class vanishes by the same point test with
one exterior factor. Every two-spinor boundary changes the
projected contact by a boundary. This proves
$[\pi_{12}B K_2]=0$ and the claimed result by the pure
calculation. The original corrected equation remains the
one used for the bulk substitution.

~~~sh
python3 -IB twelve-source.py | cmp - twelve-source.log
~~~
