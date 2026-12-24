# The pure and two-spinor terms at ten through four vectors

Use the [matched lift](high-ten.md) in all grades through seven,
with the [ordinary ninth inputs](six-reduced.md). Write $h$ for
the number of vectors and $J_0,J_2$ for the pure and two-spinor
coefficients of the tenth insertion. There is a simultaneous
boundary choice with
$$
              J_0(h)=J_2(h)=0\qquad(0\le h\le4).                 \tag{1}
$$
The ninth insertion and the interior coefficients stay fixed.

## The free equations

The pure first contact starts at seven vectors, and the
two-spinor contact at six. Indeed the ninth pure, two-spinor
and four-spinor inputs start at eight, seven and six. Only the
tree can lower the vector count by one, and it does not lower
spinor count. In particular no assumption on the homogeneous
six-spinor term at nine enters either equation.

Use the [pure gauge comparison](../../current.md#relative-colour-calculation)
first through five vectors. At fixed vector count the quotient
by free closed two- and four-form currents $D,C_4$ is acyclic
for the formal pure gauge differential. Subtract a boundary in
the quotient and lift it with its full differential, increasing
the vector count successively. Thus $J_0$ here has only even
$h$, with $h+2s+4r=24$ for $s$ metric currents and $r$ fourth
traces, with their whole derivatives. The terms with $r=0$
have been removed by the [closed adjustment](ten-pure.md#the-closed-adjustment)
at $12,11,10$ metric slots. The comparison can leave these
slots fixed, since it preserves the cycle count. The pure
representatives satisfy the free transport equation.

Write $J'_2=J_2-J_0^{(1)}$, the superscript denoting one
replacement of an old metric slot by its spinor partner. Let
$\delta$ insert the spinor bracket away from the old metric
slots. On the fourth trace it gives $4\partial B_3$, with
$B_3$ the [single exterior triple](mark-removal.md#take-the-bracket-variation-first).
Apply the [uncut gauge comparison](../lower-nine/#reduction-to-point-transport)
to $J'_2$. After eliminating one spinor momentum, the first
order-lowering differential adds one singleton and differentiates
the relative momentum. The reverse replacement contracts every
positive sum of relative degree and singleton number. The
survivors form a subcomplex containing $\delta J_0$, so the
same quotient argument works for this inhomogeneous equation.
In the resulting representatives the open paths on the spinor
pair comprise $b$ exterior triples and $c$ exterior quintuples
without relative derivatives. The other slots are the old
currents. Thus
$$
 h+3b+5c+2s+4r=22,\qquad b+c\text{ odd},\qquad c\le1 .
$$
In particular $J'_2$ here has only odd $h$. The equations in
free symbols, with $d_X$ denoting vector transport, include
$$
       \delta J_0(0)=0,\qquad
       d_XJ'_2(h)=-\delta J_0(h+1)\quad(h=1,3).                    \tag{2}
$$
Only a single triple occurs on the right. We reserve the term
with one triple and eight metric currents at $h=3$ for the
four-spinor equation below.

## The quotient by the single variation

Write $L$ for the five-dimensional first derivative space, $P$
for the polynomial momentum ring of a slot and $S_j$ for the
closed $j$-form symbols, $S_0$ the constants. Use the
[translation sequences](../../current.md#integration-and-gradient-shifts)
$$
  0\longrightarrow S_j\longrightarrow P\otimes\Lambda^{j-1}L
        \longrightarrow S_{j-1}\longrightarrow0.                 \tag{3}
$$
Their maps are induced by the exterior derivative. Total
translations preserve exactness on the tensors in question
because the Koszul weight including the four lower indices
for each vector is $50+5h>5+4h$. This applies at every shift.

For the single triple and $r$ untouched fourth traces one has
$s=9-2r$ at one vector and $s=8-2r$ at three vectors.
The triple slot is $P\otimes\Lambda^3 L$. By (3), $\delta$
from $r+1$ fourth traces is injective. After labelling the
slots the variation is the sum over the distinguished slot
of the inclusion of $S_4$, multiplied by four. Equivalently
on the symmetric tensors the adjunction to the first slot
is multiplied by $4(r+1)$. This proves $J_0(0)=0$ in (2).

The quotient of the single-triple row by this image has pieces
$$
 S_3\otimes\operatorname{Sym}^r S_4,\qquad
 \big(S_4\otimes\operatorname{Sym}^r S_4\big)/
                 \operatorname{Sym}^{r+1}S_4,                     \tag{4}
$$
with $s$ symmetric $D$ slots and the integrated vector inputs
understood. The second piece is zero for $r=0$. Otherwise it
splits off the corresponding full tensor by symmetrization
commuting with transport. It suffices to prove vanishing for
the full tensor. On all other paths the equation is homogeneous.

For $j=3,4$ shift the first $S_j$ in (4) by (3) as in the
[previous descent](mark-removal.md#vector-cohomology-at-four).
The point tests have undifferentiated rank $j-1-k$ and vector
degree $h-k$, for $0\le k\le\min(j-1,h)$, with the $s,r$
old factors. On a free slot integration by parts eliminates
its momentum, and only the Jacobian acts on the remaining
exterior indices. At $(j,h)=(3,3)$ there is also the integrated
degree-zero test with the first slot constant. If $r>0$ shift
one fourth trace once, giving point rank three and $r-1$ old
fourth traces. For $r=0$ use the [scalar vanishing](../../extension.md)
on eight $D$ slots in absolute degree five, with principal
weight $2(50-16)-8-10=50$. The top translation comparison
applies since the form syzygy order is sixteen.

The other paths are point tensors directly. Use the full
tensor of $b$ exterior powers of rank three and $c$ of rank
five, then project to the required signs. This includes the
single quintuple.

## Point groups through two vectors

Let $Q$ count the undifferentiated point indices including
$2s+4r$ on the old factors, using the remaining $r$ after a
shift. Thus $15\le Q\le21$. The marked tensor has at most
seven exterior columns. We test degrees $i=0,1,2$, also
including strict degree zero when the degree-three linear
generator occurs.

For $s>0,r\le2$ use the [rank-four stabilizer](stabilizer.md).
If $d$ is the total Taylor order on $C_4$, remove $r$ volumes
and count the first $r$ rows of the remaining covariant target.
This allows
$$
        d\le(10-r)r+i+r\le20,\qquad 50-Q-d\ge9 .
$$
The bound truncates a subcomplex since nonlinear transport
only lowers those orders. In the stabilizer filtration the
horizontal and vertical polynomial degrees have excess
$50-Q-d$, replacing $45-Q-d$ at determinant nine. For
excess through 31 the [same ranks](stabilizer.md#the-finite-test)
apply. For excess greater than 31 one has $Q+d\le18$, so the
point mark comes from a shift and has at most one column, and
$d\le3$. Filter by $d$ first. The linear tensor of the mark
and the frozen fourth traces has at most $1+r+d\le6$ exterior
columns. In this case [base contraction](../marked-scaling.md#point-assertion)
has de Rham weight at least $100-10(1+r+d)>0$. The two
arguments may be combined by taking the invariant subcomplex
with $d\le18-Q$ first and then the quotient. The latter has
free terms over the ten constant $D$ coordinates before linear
projection, and the triangular moving-frame action preserves
this truncation. Restriction to rank four is therefore injective
in the required degrees in both calculations.

For $s=0,r>0$ or $r\ge3$ use the [fourth-trace stabilizer](fourth-trace.md).
Now $d$ denotes total Taylor order on the $D$ slots. Counting
their $s$ potential strips after removing the $r$ volumes gives
$$
          d\le (9-r)s+r+i\le23,\qquad 50-Q-d\ge6>i .
$$
Indeed $s\le3$ for $r\ge3$. Freeze the $D$ orders and use
the whole polynomial jet algebra of the single divergence-free
field corresponding to $C_4$. This gives zero before linear
projection. With no old slots the point tensor alone has
size at most 21, so the excess-zero term is absent and the
strict groups through degree two vanish by the
[quadratic bound](../spin-ten/upper/#marking-a-vector).
This proves the low-degree assertions, including the linear
contribution at three.

## Three nonlinear vectors

Filter by total Taylor degree of the coefficients. For the
strict vector action the complementary weights have first row
at most ten. The [passive calculation](../spin-ten/upper/#marking-a-vector)
leaves only excess three in degree three, and we use the
quadratic arrows there. Denote by $K_i^*$ the exterior
quotient on dual quadratic fields by the transposed cubic
bracket, in degree $i$. It suffices to kill the middle
cohomology of the quadratic action between $i=2,3,4$.

Exclude $h=3,s=8$ in this step. The unshifted point tensors
are the single exterior ranks
two and three from (4), and the other path tensors above.
For each $K_3^*$ weight take its complement in width ten.
Remove one potential column of height one for every $D$, or
three for every $C_4$, and a nonempty horizontal strip on
each such slot. Intersect the result with the point tensor
types. These are necessary conditions by Pieri. The
[enumeration](ten-earliest.py) uses a superset obtained by
dropping the trace condition in the potential products.

For $s=0$ only the two ranks of (4) with $r=4$ need testing.
Freeze the Taylor orders on three fourth traces, leaving one
active field $Y$ via $C_4=\iota_Y\Omega$, with $\Omega$ the
volume. Thus the width on the active complex is nine. If
$L_m$ denotes divergence-free fields of Taylor order $m$, all
retained weights have $m\ge3$. For each point rank separately
the [marked action](../../../odd/quartic/active.py) on
$$
 K_2^*\otimes L_{m+1}^*\longrightarrow K_3^*\otimes L_m^*
       \longrightarrow K_4^*\otimes L_{m-1}^*
$$
has 87 weights, middle multiplicity 134, incoming rank zero
and outgoing rank 134. This is the ordinary bracket by a
quadratic, since the volume is invariant.

For $s>0$ freeze only the $C_4$ orders. Keep all two-form
labels active, with
$$
 T_m=\ker\big(\operatorname{Sym}^m L\otimes L\longrightarrow
                   \operatorname{Sym}^{m+1}L\big),\qquad m\ge1 .
$$
The complementary target after the point tensor and the
fourth traces is imposed on $K^*\otimes\bigotimes_i T_{m_i}$.
The differential is the sum of anticommuting quadratic
actions $d_i$ lowering $m_i$ by one, with $T_0=0$.
The target counts, before requiring symmetry on $D$, are
$$
\begin{array}{c|rrrrrrr}
 s&1&2&3&4&5&6&7\\\hline
 \text{targets}&42&1860&538&1170&27&106&1
\end{array}                                                       \tag{5}
$$
For $s\le4$ use [successive labelled actions](labelled/#the-quadratic-complex).
For the remaining cases we incorporate permutation symmetry
during the test.

### Successive constant slots

Before any symmetry projection let $Q_t$ be the quotient
complex obtained by setting the first $t$ momenta to one,
modulo the sum of all their incoming images $d_i$ from
$m_i=2$ with the other $t-1$ momenta one. Take $Q_0$ to be
the original complex. The remaining actions descend by
anticommutation. The projections $Q_{t-1}\to Q_t$ commute
with permutations of the first $t-1$ labels.

In the kernel take $d_t$ first, filtering by the sum of
the momenta after label $t$. At $m_t=1$ the space is exactly
the image from $m_t=2$, and has zero cohomology. At every
$m_t\ge2$ its cohomology agrees with the ordinary labelled
calculation on $Q_{t-1}$. In particular the full outgoing
arrow at two is used since its image embeds in the original
target. Take invariants on the first $t-1$ slots throughout.
The kernel test is therefore the usual successive calculation
on $Q_{t-1}^{S_{t-1}}$ omitting the initial $m_t=1$ branch.
Here $S_t$ in a superscript denotes the permutation group.

Vanishing of this kernel cohomology in degree three gives
injection into $H^3(Q_t)^{S_{t-1}}$. A class coming from a
fully symmetric original cocycle lands in $H^3(Q_t)^{S_t}$,
since the composite projection is $S_t$-equivariant.
Iterate through $t=2$. It remains to test the successive
labelled actions on $Q_2^{S_2}$.

For the invariant quotient use coinvariants. First divide by
$d_1$ on the constant first slot. For each new slot impose
the adjacent transposition of the last two, on all raw
columns before the preceding projection. The transposition
commutes with the relations on the first $t-2$ slots, so
their quotient can already be used. This gives all exchange
relations, and the new incoming image is conjugate to the
preceding one. This is the [two-slot algorithm](labelled/#two-constant-currents)
applied at each prefix. All permutations here have order
invertible over both residue fields.

The [record](ten-earliest.log) gives the following totals over
the successive tests. Each line adds the ranks over the stages
within that line. An intermediate remainder is carried to its
next label, so a multiplicity can occur at several stages.
$$
\begin{array}{l|r|r|r|r|r}
 &\text{blocks}&\text{middle}&\text{incoming}&\text{outgoing}&
                  \text{carried}\\\hline
\text{labelled}&3119&54342&5142&48954&246\\
\ker(Q_0\to Q_1)&1087&7178&799&6376&3\\
\ker(Q_1\to Q_2)&2165&36739&4033&32676&30\\
Q_2^{S_2}&3438&173602&15477&157483&642
\end{array}
$$
Every terminal remainder is zero. These are tests over the
residue fields of the original quadratic complex, including
its symmetric projection. Its products are reconstructed
over the rationals. The primes 1009 and 1013 exceed all
tensor degrees here, including the conversions of dual
slots to exterior fourth powers. Thus weight spaces and
the original permutation projection split over the localized
rings. By the [two rank inequalities](labelled/#ranks) the
characteristic-zero middle cohomology vanishes. No basis in
a successive quotient needs to lift to characteristic zero.

The filtrations by frozen orders and vector excess are
finite at the fixed spatial degree. This restores all jet
actions. By (3) and (4) the assertion applies on the original
integrated quotient as well.

## Removing both rows

For $h=1,3$, still reserving $h=3,s=8$, take a transport
primitive for the image of
$J'_2(h)$ in the quotient and lift it to a two-spinor term
$U_2(h-1)$. The residual term is the variation of a pure
coefficient $U_0(h)$,
$$
       J'_2(h)=d_X U_2(h-1)+\delta U_0(h).
$$
This includes the homogeneous path terms, which only need
$U_2$. Equation (2) and anticommutation give
$\delta(J_0(h+1)-d_XU_0(h))=0$. Injectivity on positive
fourth-trace count gives $J_0(h+1)=d_X U_0(h)$. Choose
the preimage in that count. Complete every $D$ in both
primitives with its spin metric. The common gauge action
on the whole marks cancels, and the full metric current
is gauge closed. Subtracting the full exceptional
differential proves (1) on these rows, retaining terms with four or
more spinors.

For each actual subtraction $-dU$ at ten take also
$-TU,-T_2U$ at eleven and twelve with the
[original left signs](../../twelve.md#the-actual-identity-and-simultaneous-changes).
For the matched pure lift at eleven use the corresponding
$-T^{[0]}U$ on the pure and two-spinor inputs. The
[formal identity](../spin-contact.md#why-the-identity-is-formal)
preserves the pure equation. The changes of $J_0,J_2$ are
pair boundaries in all grades, so they preserve the full
tenth equation and its paired correction at eight. Recompute
the later lifts on these evaluated changes. No interior
coefficient is modified.

## Eight metric currents at three vectors

First perform the above removals including all their higher
partners on the other rows. Only the coupled terms
$J'_2(3)=B_3 D^8$ and $J_0(4)=C_4 D^8$ remain in (2),
where the notation includes arbitrary vector and current jets.
Use the outgoing equation on **four** spinors. Its first
contact from nine starts at five vectors. Through four the
source is the bracket variation of the two-spinor term.
For this step use the [signed comparison](ten-cone.md#lifting-the-comparison)
before moving any poles, with the available actual and shifted
source equations through seven. It gives a shifted preimage
through six, up to an actual boundary.

The [rational Jacobi insertion](ten-principal.md#the-rational-jacobi-insertion)
on this three-vector term is zero. Indeed after transferring
derivatives off $Q=[\Psi,\Psi]/2$, test the bracket against one
independent skew matrix. Its Jacobi variation is $[Q,Q]=0$
on the signed pairings. The rational section with these
principal parts vanishes since there is no global section
with one such label. Restore the three old letters and the
spectator currents. Subtracting $J'_2(3)^{(1)}$ from the
four-spinor variable removes $\beta_D J'_2(3)$, by the
spin metric identity on each old slot.

At zero and one vectors remove the homogeneous shifted terms
by [the lower gauge-page calculation](eleven-free.md#through-two-vectors).
Use each next equation, still homogeneous through two. At two
the class of the remaining coefficient $C(2)$ satisfies
$$
       d_X[C(2)]=-\alpha\big(\delta J'_2(3)\big),\qquad
                   \delta B_3=\tfrac32\partial E_2 .              \tag{6}
$$
Here $E_2=[Q,Q,F,F]_4$ and $\alpha$ is the
[signed first-jet map](source-colours.md#keeping-all-currents)
on the free $E_2D^8$ coefficients. In particular its values lie
in $H^1(\mathcal H^{18})$ in the shifted gauge group, where
$\mathcal H^q$ is gauge cohomology at $q$ skew arguments on the
projective line with the canonical twist. Its quotient is
$H^0(\mathcal H^{19})$. The latter has zero transport group
at two by the lower calculation just used. Subtract a transport
boundary lifting a primitive of the image of $[C(2)]$ in that
quotient. This puts $[C(2)]$ in $H^1(\mathcal H^{18})$.

Take relative cochains on nonlinear vectors and project (6)
onto $K_3^*$. In fact a bracket into a cubic vector is killed
by this projection. The remaining action uses the restriction
of $[C(2)]$ to quadratics modulo the same relations on $K_2^*$.
Use the separated first-jet map on *all* open copies times
the jets of both currents. It intertwines transport. The
[signed lattice comparison](eleven-free.md#the-two-exceptional-restrictions)
gives a lift of the $K_2^*$ term to this separated space.
In the free space let $e$ be the sum of its quadratic derivative
and the projection of $\delta J'_2(3)$ on $K_3^*$ in the
prescribed $E_2D^8$ copy. Then $e$ belongs to the kernel
of the separated map. Its quadratic derivative on $K_4^*$
is zero since $d_X\delta J'_2(3)=\delta^2 J_0(4)=0$ in free
symbols.

At $(Q,i)=(18,3)$ the only kernel is the extra relation
of residual shape $(6,6)$ with three positive-derivative
two-form slots. Project its derivative onto terms still positive
on all three. A constant current cannot become positive.
This is the [three positive slots](eleven-active.log) test
with target $(10,10,10,4,4)$ and momenta at least two.
There is no incoming image, and the outgoing ranks
$11,37,35,18,3$ exhaust the middle for the first momenta
nine through thirteen. Thus $e=0$. Projecting to the
prescribed copy shows exactness of the quadratic restriction
of $\delta J'_2(3)$ on free $E_2D^8$.

Lift its primitive to relative cochains. The remaining restriction
on three quadratics is a transposed bracket and can be removed
by a primitive on one quadratic and one cubic. Higher strict
excess at three vanishes by the passive bound. Positive linear
cohomology leaves only the degree-zero strict group on one
point two-form and eight $D$'s, zero by the rank-four contraction.
This proves transport exactness on the full free coefficients.

The variation identifies the quotient of the triple slot by
the variation of $C_4$ with $S_3$ in the free $E_2$ slot, up
to its nonzero factor. In (3) with $j=3$ the cokernel $S_2$
tensored with eight $D$ slots has zero integrated transport
group in degree two. Shift twice more. The point terms are
one covector at two and a scalar at one, and the integrated
remainder is the [eight-current scalar](../../extension.md)
at absolute degree five as above. Thus the map on transport
degree three from $S_3 D^8$ to free $E_2D^8$ is injective.
This proves the required vanishing for the image of $J'_2(3)$
in the quotient. Apply the common primitive above to remove
$J'_2(3),J_0(4)$ and their metric completions. This argument
uses the specific four-spinor equation, without asserting
unconditional point vanishing on eight metric currents.

Any actual lower change made using the shifted comparison
uses its simultaneous higher partners. After the pair
subtraction use the shifted comparison on the resulting
source anew. The [full tenth pair](high-ten.md) remains
valid since the change is a pair boundary before evaluation.

~~~sh
for p in 1009 1013
do
  python3 -IB ten-earliest.py "$p" | cmp - ten-earliest.log
done
~~~
