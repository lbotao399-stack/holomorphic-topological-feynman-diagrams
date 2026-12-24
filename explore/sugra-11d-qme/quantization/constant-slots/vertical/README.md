# Removing eleven constant field strengths from the seventh primitive

Keep the [six solved equations](../../odd/through-eleven.md) and the
earlier Ward representatives. Work at unit cubic coupling with the
same integrated jets, so every vector is differentiated and field
strengths may be undifferentiated. Write $I_s$ for the coefficient
of $t^s$ on translating $F$ to $F+tf$, with $f$ a constant
two-form. Then one can choose
$$
 I_{11}Y_{11}=0,\qquad
 I_{12}\big((R_7)_{13}+d_2Y_{11}\big)=0 .                        \tag{1}
$$
This removes the [largest possible coefficients](../highest.md)
by a polynomial boundary preserving $Y_1,\ldots,Y_9$. In particular
there is no condition on the previous choices at constant field
strength beyond the solved equations and the earlier Ward choices.

Use the six-vector symbol $I_{11}Y_{11}$, denoted by $Y(f)$ below.
It has momentum degree $44$, since $2\cdot44-2\cdot6-11=65$.
The shifted equation
$$
 d_0Y_{11}=-d_2Y_9-(R_7)_{11}
$$
has zero right side at eleven constant inputs. Indeed the inserted
vector is differentiated and the other term has positive field-strength
derivatives. Thus on divergence-free vectors preserving $f$, $Y(f)$
is closed under the ordinary Lie bracket. For a wave of momentum $p_i$
and vector $X_i$ this stabilizer condition is
$$
               p_i(X_i)=0,\qquad p_i\wedge\iota_{X_i} f=0 .
$$
All wave tests have zero total momentum. We will first give the
polynomial criterion for a boundary and then prove the three
stabilizer vanishings it requires.

## Polynomial criterion

Use $V$ for the five-dimensional tangent space. Brackets on a
five-form denote its coefficient in the fixed volume $\Omega$.
Set
$$
 \Delta=[p_1\wedge\cdots\wedge p_5],\quad
 B_{ijk}=[p_i\wedge p_j\wedge p_k\wedge f],\quad
 C_{ij}=p_i(X_j),\quad
 \ell_i=\iota_{X_i}f,\quad f_{ij}=f(X_i,X_j).
$$
The indices here label waves. Work modulo $C_{ii}=0$, separately
for each $i$, and total momentum. The extra relations
$p_i\wedge\ell_i=0$ implement the image of the lowering operator
$D_f^-F=-\partial\iota_X f$ on a single form slot. Signs can be
absorbed into the preimage. In the multilinear part, every polynomial
in their ideal is such an image after taking the required slot
symmetries. In fact each relation is linear in the designated
vector, so replace that factor by the corresponding entry of $-F$,
then project onto the exterior vector slots. This projection is
equivariant for $D_f^-$.

A sufficient criterion for membership in this ideal is vanishing
on all rank-two stabilizers. The proof in this degree uses the
following facts.

1. A special-linear invariant polynomial of the specified degrees
has determinant exponent $(44+22-6)/5=12$. One may take an invariant
representative before imposing divergence by complete reducibility.
If the momenta span at most four dimensions, choose a fifth covector
direction missing from their span. There must be twelve copies of
that direction even before counting any vector components along
its dual. Each two-form supplies at most one. Thus the polynomial
vanishes on $\Delta=0$ before imposing divergence. The determinant
on the five independent covectors is irreducible, so the polynomial
is divisible by $\Delta$.

2. Inside that determinant factor we may impose all the Plücker
relations $f\wedge f=0$. In fact define $D$ by
$\iota_D\Omega=f\wedge f/2$. Then
$$
 p_i\wedge\ell_i\wedge f
      =p_i(X_i)\,\iota_D\Omega-p_i(D)\,\iota_{X_i}\Omega .
$$
Therefore $p_i(D)$ times any expression linear in $X_i$ is zero
in the quotient. By the cofactor expansion $\Delta D$ is a
polynomial combination of the five $p_i(D)$. This proves the
claim on the multilinear coefficient. No removal of the momentum
determinant from a congruence is made.

3. Modulo the Plücker relations write $f$ as a wedge of two
covectors. In a determinant expansion of the remaining polynomial
there are eleven determinants. A determinant with two covectors
of this pair gives $B_{ijk}$. A single occurrence can be paired
with a contraction on a vector to give an $\ell_i$ in that
determinant. Indeed, if there are $r$ determinants with one
occurrence and $d$ with none, there are $r+2d$ contractions on
vectors using the pair of covectors. The determinant-one
two-dimensional invariants are spanned by pairings. Every
pairing between two single determinants can be exchanged against
a pairing between two contractions by the two-dimensional
Plücker identity, leaving each single determinant paired to a
contraction. The other $d$ pairs give $f_{ij}$. This argument
uses the ordinary first fundamental theorem on vector and
covector polynomials, followed by the same theorem on the
two labels of the decomposable form. Equivalently one may first
polarize and use the volume and evaluation tensors. Straightening
is polynomial on the cone, since its defining ideal consists
of the Plücker quadrics.

A determinant with $\ell_i$ and four momenta is either zero by
$p_i\wedge\ell_i=0$ or equal up to sign to $\beta_i$, defined
by replacing $p_i$ in $\Delta$ by $\ell_i$. Choose a different
omitted momentum if necessary, with orientation adjusted to
represent $\Delta$. The definition is independent of that choice
by balance and $p_i\wedge\ell_i=0$. In the quotient
$$
             \beta_i p_i=\Delta\ell_i,\qquad
             \beta_i B_{ijk}=0,\qquad
             \beta_i C_{ij}=\Delta f_{ij}.                       \tag{2}
$$
All Plücker uses in such expressions retain the overall determinant
or supply it by the first identity. Two single insertions give
$$
        \Delta\beta_i\beta_j
                =\pm\Delta^2 f_{ij} B_{klm},
$$
by choosing $\Delta$ on the five labels $i,j,k,l,m$, replacing
the first two covectors using (2) and using
$\ell_i\wedge\ell_j=f_{ij} f$ on the cone.
For distinct $i,j,k$,
$$
             \Delta^2 f_{ij}\ell_k=0 .                             \tag{3}
$$
Indeed choose the determinant on $i,j,k$ and two further
labels. Then $\Delta^2 f_{ij}\ell_k=\Delta p_k f_{ij}\beta_k$.
Inside $\beta_k$ use
$f_{ij}\ell_k=f_{kj}\ell_i+f_{ik}\ell_j$ on the decomposable cone,
retaining the outer determinant. Both terms vanish by
$p_i\wedge\ell_i=p_j\wedge\ell_j=0$. The same calculation
removes two disjoint factors $f_{ij},f_{kl}$.

Consequently the three kinds of representatives needed, in order,
are
$$
 \Delta P(B,C),\qquad
 \Delta\beta_i P_i(B,C),\qquad
 \Delta^2 f_{ij}P_{ij}(B,C),                                    \tag{4}
$$
with respectively eleven, ten and ten $B$ factors and one $C$
for each remaining vector. The last type with three or more
single insertions before reduction is zero by (3). For the middle
type, remove $p_i$ in the other factors by (2), allowing terms
of the last type. For the last type one may omit $p_i,p_j$ in
the remaining factors. Indeed $f_{ij} p_i\wedge f=0$ on multiplying
by the outer determinant, by $f_{ij}p_i=C_{ij}\ell_i$ and
$\ell_i\wedge f=0$ on the cone. Contracting this identity with
$X_k$ gives $f_{ij} C_{ik} f=f_{ij}p_i\wedge\ell_k$. The latter
vanishes with the two determinants by (3). There is always a
spare $B$ to supply this factor $f$. The same argument works
at $j$. Thus the remaining momenta may also be balanced in
their $B,C$ occurrences, modulo the following types in (4).

## Straightening a zero restriction

For rank-two $f$ write $K=\ker f$, a three-space. Take $m=6,5,4$
successive remaining labels. Restrict $p_i$ to $z_i\in K^*$ and
the remaining vectors to $X_i\in K$. Then $B_{ijk}$ are normal
three-by-three minors and $C_{ij}=z_i(X_j)$. A polynomial of
these quantities with a positive number of minors which vanishes
on all such balanced, divergence-free inputs belongs to the
ideal of Plücker quadrics, $\ell_i$, balance and $C_{ii}$ on
the remaining labels.

Here is a proof including the incidence at the cone vertex.
Identify the two-form with a three-vector by the volume.
For degree $d>0$ in a decomposable three-vector, the coordinate
space is the Schur representation of shape $(d,d,d)$ on $V^*$.
Tensor by one copy of $V^*$ for each vector argument. Restriction
to the space of the three-vector in all these arguments kills
exactly the paths in the successive one-box branching rule
ending in a fourth or fifth row. Indeed on a fixed three-space
all shapes of at most three rows and all their branching
multiplicities survive. This follows by applying the same Young
symmetrizers to three basis covectors and taking the three-vector
to be the volume vector. At each fixed shape this sees the
entire multiplicity space, so varying the three-space detects
those summands.

The kernel just described is generated by wedging one vector
with the three-vector, equivalently the relations $\ell_i$.
At the first step the only extra shape is $(d,d,d,1)$.
A wedge with one of the $d$ copies gives this component with
nonzero image, by multiplying the degree-one wedge by any
nonzero degree-$(d-1)$ section. Its coefficients vanish on
restriction, and the multiplicity is one. In a path ending
below row three, the first new box of row four can be moved
to the first step by adjacent exchanges. It was already
addable to $(d,d,d)$ and the earlier new boxes are in the
first three rows. Every such exchange has nonzero off-diagonal
coefficient in the Young seminormal basis. Starting with all
paths having that box first, their span under permutations
therefore contains every such path. This proves ideal generation
in this multilinear degree.

For the divergence equations on the three-space, eliminate one
momentum by balance. The equations $z_i(X_i)=0$ are a reduced
complete intersection. Away from zero momenta this is a vector
bundle over the momentum open. A locus with $k<m$ zero momenta
loses $3k$ base dimensions when the remaining family contains
at least two entries, and gains $k$ fibre dimensions. All zero
momenta lose $3(m-1)$ and gain $m$. Thus no component of
codimension at most the number of equations can be hidden there.
The ideal is a complete intersection by the dimension count,
unmixed, and generically reduced. Hence vanishing is membership
in this ideal. Take the homogeneous determinant component of
the coefficients of the divergence equations. The first
fundamental theorem writes them using normal minors and
evaluations, since the exponent is positive. Lift them by
$B,C$ before applying the preceding three-vector argument.
This proves the assertion with divergence included.

Apply this argument to (4) successively. The first restriction
has only vertical vectors, and the determinant is nonzero for
generic normal momenta after choosing the horizontal components.
After removing its zero polynomial, all remaining terms have
at least one $\ell_i$ or a contraction $f_{ij}$. This follows
by the same straightening with the exposed $\ell_i$ retained,
or by first expanding its equivariant coefficient in determinants
and evaluations. A determinant containing both $\ell_i$ and
a full copy of $f$ vanishes. With one other covector of the
decomposable pair, it may be exchanged against its partner
using the binary pairing identity. More intrinsically, count
the two covectors used for each $\ell_i$ by writing
$\ell_i=\iota_{X_i}f$. In the binary pairing expansion the
distinguished $X_i$ still occurs on the pair, never on a momentum.
Thus at least that horizontal occurrence is retained.

Next take a single plane Hamiltonian wave at label $i$, of
momentum in the two-plane of $f$ and vector chosen with
$\ell_i=p_i$. Take the others vertical. Here $\beta_i=\Delta$.
The remaining normal momenta are arbitrary balanced momenta,
and again $\Delta$ can be chosen nonzero generically.
The straightening now applies to $P_i$ and exposes a further
horizontal occurrence, with (2) also allowing the last type.
Finally take two such Hamiltonians at $i,j$ with independent
momenta in the plane. The coefficient $\Delta^2 f_{ij}$ is
generically nonzero and all other pairs vanish. Straightening
$P_{ij}$ gives zero by (3). Hence the stabilizer tests below
suffice for the polynomial image criterion.

## The normal equations

Choose coordinates with $f$ the area of the first two directions,
and take the other three coordinates for $K$ with the complementary
volume. A vertical test is a wave with vector $X_i\in K$ and
arbitrary momentum with normal part $z_i$. For a normal polynomial
$P$, let $Q_{ij}(P)$ replace the two slots $i,j$ by the single wave
$$
       (z_i+z_j,\ z_j(X_i)X_j-z_i(X_j)X_i).
$$
Retain this wave at position $i$ and omit position $j$ for $i<j$.
With all six tests vertical the first polynomial in (4) gives
$\Delta P$. Here $P$ is symmetric in the waves, by exterior
alternation of $Y$ and of the balanced determinant. It has normal
determinant exponent eleven. On seven vertical waves its equation
is
$$
    \sum_{\substack{i<j\\\text{wave pairs}}}
                  (v_i-v_j)Q_{ij}(P)=0,
       \qquad \sum_{\substack{i\\\text{waves}}}v_i z_i=0 .       \tag{5}
$$
Indeed the signed five-by-five minors omitting $i,j$ of the
five-by-seven momentum matrix are the Plücker coordinates of
its kernel. It is spanned by the constant vector and $v$. The
two horizontal momentum rows range over all choices killing
these two vectors, so (5) holds for arbitrary $v$ on the normal
kernel by density.

After the first restriction has been removed, a Hamiltonian and
five vertical waves give $\Delta^2 P_1$ up to an overall sign,
where $P_1$ is alternating and has normal determinant exponent ten.
The mixed bracket of the Hamiltonian with a vertical wave is
vertical. Thus (5) is replaced on the six vertical labels by
$$
 \sum_{\substack{i<j\\\text{vertical pairs}}}
           (-1)^j(v_i-v_j)^2Q_{ij}(P_1)=0,
       \qquad \sum_{\substack{i\\\text{vertical waves}}} v_i z_i=0 .   \tag{6}
$$
In fact take the four-by-six matrix of the normal rows and the
one horizontal row transverse to the fixed Hamiltonian momentum.
It is balanced, and its four-by-four minors supply the two omitted
labels in $\Delta$. The row transverse to that momentum is
arbitrary subject to annihilating the constant vector and $v$.
The remaining horizontal row supplies the total momentum. Moving
the bracket from first position to the earlier of the two labels
gives the displayed sign, up to one common sign.

After these tests, two Hamiltonians and four vertical waves give
the final normal polynomial of determinant exponent twelve,
alternating in those four waves. The horizontal factor is the
cube of the area of the two plane momenta, up to sign. Its
equation on five vertical waves has just the signs $(-1)^j$
in (6), since no horizontal momentum of a vertical wave occurs.
Interactions with a Hamiltonian give the previous zero tests.

## A zero normal momentum

For (5) set $R_i(P)=\sum_{\substack{j\ne i\\\text{wave labels}}}Q_{ij}(P)$, using the bracket
with $i$ first even when $i>j$. The sum runs over the other
wave labels. Symmetry makes (5) equivalent to
$$
                         R_i(P)=z_i(W)
$$
with the same vector $W$ for all seven labels. It can be computed
regularly on any chart with three independent $z_i$.
Let $P^{(k)}$ in this paragraph only denote $P$ with $k$ zero
normal momenta and their vectors retained as spectators.

Take one momentum $z_0=t\xi$, vector $u$, with $\xi(u)=0$.
Vary the other momenta and amplitudes smoothly to keep
conservation and divergence. In $R_0(P)$ the terms
$z_j(u)$ multiplying a common polynomial sum to zero. The
first derivative at zero is therefore the action on the six
other slots of
$$
  \delta z_j=z_j(u)\xi,\qquad \delta X_j=-\xi(X_j)u .
$$
This is the infinitesimal special-linear action and vanishes.
Hence $\xi(W|_{z_0=0})=0$ for every $\xi$ annihilating $u$.
The vector $W$ is linear in $u$, so at zero momentum it is a
scalar multiple of $u$ with scalar independent of $u$.
In $R_j(P)$ for an active label, the term from this zero wave
is $-z_j(u)P$. Thus
$$
                    R_j(P^{(1)}(u))=z_j(u)\,H
$$
for some scalar $H$ independent of $u$. Here and in the next
two equations the bracket sums involve only active labels.

Give a second active label momentum $t\xi$ and vector $w$,
with $\xi(w)=0$. Differentiate its last equation at zero.
The action on the active slots is as just computed, now with
$w$ instead of $u$. The missing spectator action is
$-\xi(u)P^{(1)}(w)$, so the active action is $+\xi(u)P^{(1)}(w)$.
Consequently $H$ at this second zero is exactly $P^{(1)}(w)$.
Putting the second zero in the remaining equations gives
$$
          R_j(P^{(2)}(u,w))=z_j(u)P^{(1)}(w)+z_j(w)P^{(1)}(u).
$$
Inserting a third zero of vector $x$ gives
$$
 R_j(P^{(3)}(u,w,x))=
 z_j(u)P^{(2)}(w,x)+z_j(w)P^{(2)}(u,x)+z_j(x)P^{(2)}(u,w).
$$
At three zeros the remaining three normal momenta sum to zero,
so every normal minor vanishes. Thus $P^{(3)}=0$. Taking the three
spectator vectors equal and polarizing gives $P^{(2)}=0$.
The previous equation similarly gives $P^{(1)}=0$. This proves
vanishing of $P$ at every single zero normal momentum, including
the special configurations by polynomiality.

## Expanding about four nonzero normal momenta

Call a momentum soft here when scaled as $t\xi$ at fixed
amplitude $u$, $\xi(u)=0$. Use four unscaled labels in addition.
Normalize the first three unscaled covectors to the three
coordinate covectors. At the fourth, retain two independent
amplitudes using the first two coordinates, the third determined
by divergence. In this chart there are $2^4=16$ amplitude
components on the four labels.

For (5) take three soft waves with $\xi$'s summing to $T$.
The fourth unscaled momentum is $-(1,1,1)-tT$.
Use the weight vector with first three entries $1+tT_i$,
fourth entry one and zero on soft labels. Unscaled pair brackets
leave three soft arguments of $P$. All eleven normal minors then
vanish at $t=0$, so the terms vanish through order ten.
Soft pair brackets have weight zero. A remaining bracket
takes an unscaled slot and a soft slot to an unscaled slot,
leaving $P$ with two soft arguments. The preceding vanishing
makes the lowest degrees $(1,1)$. The possible coefficients at
orders two and three belong respectively to
$$
 16\binom{8+1}{2}=576,\qquad 16\cdot8\cdot15=1920
$$
dimensions. Indeed a single soft amplitude linear in its momentum
has nine entries modulo its trace. At second degree there are
$6\cdot3-3=15$ entries modulo the three multiples of the trace.
Symmetry identifies the two orders of the slots. Terms with a
fourth-order coefficient of $P$ cancel from the fourth-order
equation because the constant unscaled weights are equal and
the four unscaled momenta sum to zero at $t=0$. Thus the test
of order four uses just the displayed $2496$ unknowns.
Its [exact rank](rank-two.log) is $2496$.

For (6) take two soft waves. Give them arbitrary weights $a,b$
and take the fourth unscaled weight zero. The first three
weights are the entries of $-t(a\xi_1+b\xi_2)$.
Now an unscaled pair leaves two soft arguments of the
five-wave polynomial, so the ten normal minors vanish at
$t=0$. For a mixed bracket the remaining single soft argument
has $3$ coefficients at degree zero and $8$ at degree one.
Terms involving its degree two cancel by the same sum of
unscaled momenta. Keep the bracket of the two soft waves,
which already carries one power of $t$. The [second-degree
test](rank-two.log) has rank $176=16(3+8)$.

For explicit details of the two ranks, the
[calculation](rank-two.py) restores the coordinate frame after
each mixed bracket. If the affected slot is $i\le3$ and the
added covector is $t\xi$, the matrix $A$ of the first three
rows is the identity with row $i$ increased by $t\xi$.
Otherwise $A$ is the identity. Write $\delta=\det A$.
Evaluate the unknown coefficients on covectors composed with
$A^{-1}$ and vectors acted on by $A$. Include $\delta^{11}$
or $\delta^{10}$ respectively. In the first case the two
soft orders use $\delta^{9},\delta^8$ after replacing each
remaining soft covector by its product with the adjugate.
In the second case use $\delta^{10},\delta^9$. This gives
polynomial tests even at $\delta=0$. Each of the four
transformed vector factors has degree at most two in $t$,
and their product has degree at most five. Indeed a shear
on the affected row contributes only in the omitted component
of that slot, and the fourth unscaled amplitude has initial
degree one. Each transformed remaining soft covector with the
adjugate has degree at most two and its vector degree at most
one. With the weight and determinant, the total degree is
at most $8+5+6+2+1=22$ at soft order three and at most
$9+5+4+2+1=21$ at order two in (5). In (6) the bound is
at most $10+5+2+1+2=20$. Interpolation at $0,\ldots,24$
therefore recovers the coefficients exactly.

## The five- and six-wave first derivatives

On balanced nonzero normal waves define the simultaneous variation
$D_v(g)$ for a traceless matrix $g$ and weights with
$\sum_{\text{wave labels }i}v_i z_i=0$ by
$$
         \delta z_i=v_i z_i g,\qquad \delta X_i=-v_i g X_i .
$$
This preserves balance and divergence to first order. In (5) write
$S(g)$ for the coefficient of a single soft wave $t\xi,u$ at
order one in $P$, with $g=u\otimes\xi$. It is well defined on
the five other balanced waves since the constant term vanishes.
The rank-one traceless matrices span the traceless matrices, and
the eight first-order coordinates identify this dependence with
a linear function on them.

Use (5) on five unscaled waves with two soft waves
$t_1\xi_1,u_1$ and $t_2\xi_2,u_2$. Take both soft weights zero
and extend an arbitrary relation among the five unscaled momenta
to nearby values as a relation on those same five momenta.
The coefficient of $t_1t_2$ of the unscaled brackets vanishes
by the $576$-component calculation. The soft pair has zero weight.
A mixed bracket acting on slot $i$ replaces its vector by
$-z_i(u)X_i+t\xi(X_i)u$ and adds $t\xi$ to its momentum.
The constant multiplier $-z_i(u)$ times the common unmerged
polynomial cancels in the sum by the relation. For this
subtraction one may use any local polynomial extension of the
symbol to momenta before balance. The derivative remaining in
the sum is tangent to balance and does not depend on this extension.
Equivalently expand first in one soft variable with the other
fixed and then take its linear coefficient. With
$g_j=u_j\otimes\xi_j$ one obtains
$$
              D_v(g_1)S(g_2)+D_v(g_2)S(g_1)=0 .                 \tag{7}
$$
By bilinearity this is the polarization of $D_v(g)S(g)=0$.
Once $S$ is removed, the same calculation on six unscaled
waves and one soft wave with weight zero gives
$$
                             D_v(g)P=0 .                         \tag{8}
$$

For the alternating polynomial $P_1$ of (6), use five unscaled
waves and a single soft wave $t\xi,u$ with arbitrary weight $a$.
At the first three coordinate covectors and fourth momentum $q$
take weights
$$
           (-q-at\xi,\ 1,\ 0,\ a).
$$
Here the first entry denotes three numbers. The fifth momentum
is $-(1,1,1)-q-t\xi$. Write $v=(-q,1,0)$ on the five unscaled
labels. In the coefficient of $at$ the unscaled pair terms
vanish by the one-soft test. The mixed terms have common sign.
The first-order change of their squared weights contributes
a multiple of $P_1$ in addition to the variation in (8).
Explicitly, differentiate
$(v_i-a-at\xi_i)^2$ at $a=0$ for the first three entries,
and use $(v_i-a)^2$ elsewhere. On the constant multiplier
$-z_i(u)$ the extra coefficient is $2v_i\xi_i z_i(u)$.
The common zeroth-order sum is zero because the weights $v$
are a relation even with the perturbed fifth momentum.
Dividing by two yields
$$
          D_v(g)P_1+\operatorname{tr}(L)P_1=0,\qquad
              L=\operatorname{diag}(v_1,v_2,v_3)g .               \tag{9}
$$

Here is the finite test on these three equations. For $m=5,6$
use three coordinate covectors, then $m-4$ variable rows $q_k$,
and the last row fixed by balance. Give the $k$th variable row
weight one, the coordinate rows the three entries of $-q_k$,
and the remaining rows zero. For (7) and (8) it suffices to
use these particular relations. The infinitesimal return to the
coordinate frame on the first three rows has matrix $L$ above.
The infinitesimal changes of the variable rows, free vector
coordinates and the argument $H$ of $S$ in the returned frame are
$$
       \delta q_i=q_i(v_i g-L),\qquad
       \delta X_i=(L-v_i g)X_i,\qquad
       \delta H=LH-HL .
$$
In the first formula $v_i$ is the weight of the corresponding
variable row. The coefficient term in each equation is
$11\operatorname{tr}(L)$, from normal exponent eleven in
(7),(8) and from $10+1$ in (9). For each coordinate row omit
its corresponding vector component. For every other row use
the first two vector components and solve for the last by
divergence. Thus each vector slot has dimension two.

The [first-derivative matrices](rank-two.py) use all coefficients
of $g$, quadratic in (7) and linear otherwise. Use the point
$q_1=(2,3,7)$, and $q_2=(-3,9,6)$ when present. In (7) the
first matrix has rank $896$ on $1024=2^5\cdot8\cdot4$ columns.
Adjoin the derivatives of the equations with respect to all
three free coordinates. The matrix has rank
$$
                 2560=2^5\cdot8\cdot(1+3+6)
$$
on the values, first derivatives and symmetric second derivatives.
In (8) and (9) the first matrices already have ranks
$448=2^6(1+6)$ and $128=2^5(1+3)$ on all columns.
Each full column rank holds on a dense open in characteristic zero.
Thus $S=0$, then $P=0$, and after the one-Hamiltonian reduction
also $P_1=0$.

In the two-Hamiltonian case there are just four balanced normal
waves. They have no free momentum after frame normalization.
Use the ordinary alternating bracket equation on five waves
and restore the three coordinate rows after each bracket, including
the twelfth power of their determinant. The [rank](rank-two.log)
is sixteen on the $2^4$ remaining coefficients. This proves the
last stabilizer vanishing.

## The exact change on unrestricted jets

The polynomial criterion now writes $Y(f)=D^-_f Z(f)$ for an
integrated symbol with five vectors, one field strength and
ten explicit copies of $f$. Project to the stated symmetries,
special-linear invariants and jet degree $43$. It can be
represented by a density with all six nonconstant slots
differentiated. Indeed if any of those momenta vanishes,
the other five have rank at most four by balance. The same
determinant count as before gives zero even with the eleven
two-forms separately polarized. Hence each individual
constant insertion vanishes. For simultaneous positivity the
[translation bound](../../wall/current.md#integration-and-gradient-shifts)
applies with weight $43+4\cdot5+2=65$. Truncating the form slot
to positive derivatives adds a constant quotient of weight two.
With the five vector quotients the required threshold is at
most $5+4\cdot5+2=27$. This also shows that the integrated
coefficient comparison uses no specialization of momentum.

In such a density replace the ten explicit copies of $f$ by
$F$ and call the generator $Z_{11}$. Its two highest coefficients
are $I_{11}Z_{11}=0$ and $I_{10}Z_{11}=Z(f)$. Therefore
$$
 I_{11}d_0 Z_{11}
    =d_0 I_{11}Z_{11}+D^-_f I_{10}Z_{11}=I_{11}Y_{11}.
$$
Subtract $QZ_{11}$ at this order. The six equations stay solved,
the first five primitives are unchanged, and the change at thirteen
is $-d_2Z_{11}$. Equivalently the shift in
$(R_7)_{13}+d_2Y_{11}$ is $+d_0d_2 Z_{11}$.
This proves (1). The [three-constant criterion](../ward-three.md)
still requires $I_3Y_{11}=0$ or the corresponding four-constant
vanishing on the right side. The intervening counts remain open.

## Replay

Use Python 3.11 or later with NumPy and python-flint. Both primes
give the same [transcript](rank-two.log). Sampling only selects
rows of polynomial identities. For the first-derivative tests
the denominators are products of nonzero third components of the
noncoordinate rows at the indicated points. All interpolation
and ranks use exact finite-field arithmetic.

~~~sh
python3 -B rank-two.py --prime 1009 | cmp - rank-two.log
python3 -B rank-two.py --prime 1013 | cmp - rank-two.log
~~~
