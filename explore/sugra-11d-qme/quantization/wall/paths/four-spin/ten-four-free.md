# The inhomogeneous four-spinor equation at determinant ten

Use the [tenth pair at five and six](ten-six.md), with the
[earlier rows removed](ten-earliest.md). Denote the ninth
reduced terms on two, four and six spinors by $Z'_7,C'(6),Y'_5$,
respectively. Subscripts and numbers in parentheses count
vector fields. Write $J_0,J_2$ for the pure and two-spinor
terms at ten. Use $d_g$ for gauge splitting with abelian
spinors, $d_X$ for vector transport and $\delta=\beta-\beta_D$
for bracket substitution away from the old metric slots.

There is a simultaneous choice with the following properties.

* $J_2(5)$ consists of just the single marks $B_3,B_5$ of the
  [first two rows](ten-six.md), with their old currents.
* The actual four-spinor coefficient at ten vanishes below four
  vectors. At four it is the evaluation of a free coefficient
  $C_{\rm free}(4)$ in the [homogeneous table](eleven-free.md).
  On the free symbols it satisfies
  $$
      d_X C_{\rm free}(4)
         =-\delta J_2(5)-A C'(6)-\sigma Y'_5.                    \tag{1}
  $$
* In the [constrained lift](constrained.md) its paired residue
  at four has the ordinary contact of this same representative.
  No change in the constrained evaluation kernel is needed at
  four. Keep the full paired residue from five and the error
  at seven.

Here $A$ replaces one vector by $R$, the no-vector two-current
part of the [first tree](seven-cartan.md#the-extra-tree).
The operation $\sigma$ replaces a bracket $Q=[\Psi,\Psi]/2$
by $\iota_R F$ with $F$ the skew first jet. Both are odd
derivations on the indicated products, with their entire spatial
derivatives. In particular (1) keeps the differentiated old
currents and all relative orders of the product terms.

## The source at five

Use the original poles of the [shifted source](ten-principal.md),
including the [ordinary six-to-four insertion](simultaneous-seven.md)
and retaining the separate eighth-row tree at seven. Write
$\mathcal P$ for signed principal parts and
$$
 \mathbb D(B,Y)=(d_S B-\operatorname{pp}Y,-d_S Y),
        \qquad d_S=d_g+d_X .
$$
Apply the [signed comparison](ten-cone.md#lifting-the-comparison)
through six using the given equation at seven. Make the actual
boundary change in that calculation with its two higher partners.
Thus before moving poles the actual coefficient through six is
the evaluation of $\mathcal U$ with $\mathbb D\mathcal U=-\mathcal A$.
The source is zero through four vectors.

First write $J_2(5)=Z+M$. The first term has the two single
paths. The second has three exterior triples on one spinor pair
and four old metric currents $D$. By [the gauge equation at six](ten-six.md#the-gauge-equation-at-six),
$$
 \begin{aligned}
    d_XM&=0,\\
    d_X Z&=-\delta J_0(6)-A Z'_7-\sigma C'(6).
 \end{aligned}                                                    \tag{2}
$$
Use $(1)$ as a superscript for one spin-metric replacement. In
the shifted variable add
$$
       (\mathcal P(U_4-J_2(5)^{(1)}),0)
$$
at five and subtract its full $\mathbb D$ from the source.
Here $U_4$ is the [oriented tangent primitive](ten-five-tangent.md).
Its gauge differential extracts the six-to-four hexagon less
$\sigma Y'_5$. The metric identity is
$d_g J_2(5)^{(1)}=-\beta_D J_2(5)$. The only other first
contact at this count is $A C'(6)$. Neither of the
[two Hessians](ten-principal.md#the-two-hessians) occurs here.

The rational Jacobi insertion $Y_{\mathcal J}(Z)$ is zero.
After integrating derivatives off the entire bracket, test
its coefficient by one independent skew matrix. The variation
of $Q$ is $[Q,Q]=0$ and there is no global section on that
one label. Restore the whole triple or quintuple afterwards.
Consequently the adjusted source at five is
$$
       (\mathcal P L,0)+\rho M,\qquad
       L=\delta Z+A C'(6)+\sigma Y'_5,\qquad
       \rho M=(\mathcal P\delta M,Y_{\mathcal J}(M)).            \tag{3}
$$
Every expression here uses the original signed projection.
Keep the differential of the change at six as well.

## Closure before the spinor evaluation

Use the marks $B_j,E_j,T_j$ with one, two and three brackets
respectively and $j$ copies of $F$ in their symmetric trace.
For $C_4$ use just the four first jets. The substitution
rules in (1) and (2) are
$$
\begin{array}{c|cc}
 &\delta&\sigma\\\hline
 C_4&4\partial B_3&0\\
 B_j&\tfrac j2\partial E_{j-1}&
       \tfrac14\iota_R C_4\ (j=3),\quad 0\ (j=5)\\
 E_j&\tfrac j3\partial T_{j-1}&\tfrac{2}{j+1}\iota_R B_{j+1}\\
 T_j&\text{unused}&\tfrac{3}{j+1}\iota_R E_{j+1}
\end{array}
$$
The last entry is zero at $j=5$. The factors count the identical
entries before and after differentiation or contraction. The odd
product rule puts the sign of the [wheel gradient](ten-five-tangent.md#the-remaining-free-terms)
on each term, including $E_2 B_3$. In $\sigma C'(6)$ this is
the [two-bracket calculation](two-mark.md#the-primitive).

On these symbols the anticommutators needed below are
$$
 \{d_X,A\}=-\mathcal L_R,\qquad
 \{\delta,\sigma\}=\mathcal L_R,\qquad
 \{\delta,A\}=\{d_X,\sigma\}=0 .                                 \tag{4}
$$
The Lie derivative here acts on the marks, fixing vector
arguments. In fact $d_X R=-[X,R]$ cancels the replacement in
$d_X X=-[X,X]/2$. On a transported form the replacement in
$-\mathcal L_X$ gives $-\mathcal L_R$. On $D$ this is zero.
Indeed $\iota_R\Omega$ is the prescribed multiple of $D\wedge D$,
where $\Omega$ is the volume. Contraction of $D^3=0$ in dimension
five by an arbitrary vector gives $\iota_R D=0$, and $D$ is
closed. The second identity follows from the table by
$\partial\iota_R+\iota_R\partial=\mathcal L_R$ on $C_4,B_j,E_j$.
The last two identities use $\delta R=0$ and naturality of
contraction. All identities extend to whole jets.

Using (2), $d_X C'(6)=-\delta Z'_7$ and the
[six-spinor equation](six-transport.md),
$$
 \begin{aligned}
 d_X L
   &=-\delta d_X Z-\mathcal L_R C'(6)-A d_X C'(6)
                                              -\sigma d_XY'_5\\
   &=\delta^2 J_0(6)+\{\delta,A\}Z'_7
           +(\{\delta,\sigma\}-\mathcal L_R) C'(6)=0 .
 \end{aligned}
$$
Here $\delta^2=0$ on the fourth traces by $\partial^2=0$ and
odd exchange. This is an equality on free coefficients.

## Three triples and the rational section

For an arbitrary coefficient $U$ on the three triples with
the same old currents, $\rho U$ is a shifted gauge cocycle
and $\mathbb D\rho U=-\rho d_XU$. Indeed these identities
hold for the [lifted bracket](ten-principal.md#the-rational-jacobi-insertion)
with $\beta$ on a gauge-closed representative, and the
difference on the first component is the gauge boundary of
the spin-metric replacement. All open letters are first jets,
including $\partial Q$, and transport is the Lie derivative
on the whole old current jets.

Take the projection of this cocycle to $H^0(\mathcal H^{17})$
in the shifted gauge group of effective degree sixteen. Here
$\mathcal H^q$ denotes the gauge cohomology sheaf with the
canonical twist. Away from the poles the projection is exactly
the generic gauge class of $Y_{\mathcal J}(U)$. We show that
it injects on the graded term with four old currents and nine
open letters.

First the rational Jacobi tensor before inserting the old
matrix is a **nonzero** scalar multiple of the vacuum at the
generic point. There are no open labels. At the root of the
pairing $(12)(34)$ the two skew actions have their two indices
tied across the pairs. Their two creation factors on each pair
give the square of the empty mixed bridge with a nonzero
coefficient. Equivalently for any two distinct orthogonal
directions the two possible orders of the skew indices give
the same product of the two antisymmetric matrices. The
[principal-part rule](source-poles.md#principal-parts) gives a
pole of order three. The aligned four even flips preserve it,
and the other pairings have different roots by the
[parallel-root calculation](finite-pair.md#the-two-parallel-roots).
Alternating the four labels preserves the Jacobi tensor
because the pairings are its alternating sum.

The old matrix has Clifford exterior degree six and is skew
for the spin metric. Its two slots give equal contributions to
the Jacobi insertion by skew transpose and spinor alternation.
Upon alternating the resulting four flags the old matrix acts
on each of the four slots with the same sign. Explicitly, moving
a distinguished slot to the last position contributes the
same permutation sign from the alternating Jacobi tensor as
from alternation of the input. There are no derivatives on
these flags in the point representative.

Choose the two creation projections of the four coordinate
axes at a variable null plane as the columns
$$
 v_1=(1,-t),\quad v_2=(\mathrm i,\mathrm i t),\quad
 v_3=(t,1),\quad v_4=(\mathrm i t,-\mathrm i).
$$
The two rows are null and mutually orthogonal. A sign change of
one column can select the other ruling and leaves all sixth
powers unchanged. At the highest open path count the Clifford
action uses only creation. Each of the three triples on a
given slot now has the same symmetric species factor $v_i^2$.
Lowerings join paths or close them. Test each species factor
by the square of the functional $(1,r)$. The scalar on the
entire exterior product of three triples is a nonzero common
factor times
$$
     (1-tr)^6-(1+tr)^6+(t+r)^6-(t-r)^6.
$$
The coefficient of $r$ is $12(t^5-t)$. This proves injectivity:
after this test the three odd words have exactly their original
exterior product in the first-jet space. At the generic point the
[singleton elimination](lattice.md#from-the-open-calculation-to-principal-parts)
leaves the singleton-free exterior words independent, with
new closures suppressed. Derivatives on the old currents are
spectators. In particular neither of the spatial types
$(3,2,2,2,0)$ and $(3,3,1,1,1)$ is lost. The other free marks
have zero generic section, since they are represented by
principal parts alone.

## Lifting the inhomogeneous equation

Remove the shifted terms below four by the
[lower transport calculation](eleven-free.md#through-two-vectors)
and its [three-vector test](eleven-free.md#three-through-five-vectors).
The equation at four is still homogeneous. In gauge cohomology
the equation at five is
$$
       d_X[\mathcal U(4)]=-[ (\mathcal P L,0)]-[\rho M] .
$$
Extend the free transport map of the homogeneous calculation by
the three-triple space, using $(-1)^h\rho$ at vector count $h$.
This sign makes it a chain map. The right side corresponds to
free source $(L,-M)$ with overall minus sign.

For the [cone on the transport map](four-vectors.md#lifting-the-inhomogeneous-equation)
the kernel on the fifth passive list is still zero. The new
summand injects generically as proved above, independently of
the previous marks. In the cokernel at four the only change
is the removal of these copies from the torsion-free section
term with nine open letters and four old two-forms. The
[active ranks](eleven-active.log) apply to every remaining
open multiplicity with all four old jets active. In detail,
filter by open degree and current count as in the homogeneous
argument. On the graded section term the new map is the same
injection tensored with the whole current jets. Its image
splits on the passive open factors by linear equivariance.
The [signed lattice ranks](eleven-free.md#the-two-exceptional-restrictions)
give equality with the separated section calculation at the
incoming restriction $(17,3)$, so its primitives lift after
passing to the quotient as well. The outgoing restriction
needs only the injection of the section subspace there.
The old marked copies, including root torsion at positive
relative order, are unchanged. Thus the same finite filtrations
give vanishing in degree four of this extended cone.

It follows that one can take
$$
  \mathcal U(4)=(\mathcal P C_{\rm free}(4),0)+\rho U,\qquad
          d_X C_{\rm free}(4)=-L,\qquad d_XU=M .                   \tag{5}
$$
In passing from the gauge equation to (5) subtract the
differential of a gauge-closed primitive at three and a
remaining gauge boundary at four with its full differential.

Subtract the full exceptional boundary of $U+U^{(1)}$ at ten,
as in the [local choice at nine](eight-four.md#a-local-choice-through-eight).
Its two-spinor entry is $d_XU$, and the four-spinor entry is
$\delta U+(d_XU)^{(1)}$. In the adjusted variable the latter
metric entry cancels the change of $-J_2(5)^{(1)}$. Thus
subtract $\rho U$ from the shifted variable and its negative
differential from the source, removing precisely $\rho M$.
The lower term $J_2(5)$ now equals $Z$, giving (1).
Keep the higher spinor changes and the contacts $-T,-T_2$
on every actual primitive at eleven and twelve. In particular
use $-T^{[0]}U$ for the corresponding change of the pure
eleventh lift. The full tenth pair changes by a pair boundary
and the eighth-row correction at nine stays fixed.

## The image at the local pole

The issue at four is that a local transport primitive for a
five-vector rational component could alter the four-vector
paired residue. We choose a transport primitive **before** the
pole move.

Use $\mathcal Q$ for the [local quotient](constrained.md#through-six)
at infinity, with both local grades at least seven and with the
pure second rotations imposed. Its differential is $-d_S$ and
its gauge degree fifteen has sixteen skew letters. For a
principal part $B$ let $L_\infty B$ be its negative Laurent
polynomial there in the fixed frame. For a signed shifted gauge
cocycle of effective degree fifteen take
$$
    \pi[(B,Y)]=[Y-d_g L_\infty B]\in H^{15}(\mathcal Q).
                                                                    \tag{6}
$$
The difference is regular by $d_g B=\operatorname{pp}Y$.
For a gauge boundary $\mathbb D_g(B',Y')$ the difference is
$$
  -d_g\big(
      Y'-L_\infty\operatorname{pp}Y'
       +L_\infty d_gB'-d_g L_\infty B'
     \big).
$$
Both differences in parentheses are regular. Thus (6) is
well defined, also after averaging the second rotations.
The vector action commutes with Laurent extraction. With
$\mathbb D_X(B,Y)=(d_X B,-d_XY)$ this gives
$\pi\mathbb D_X=-d_X\pi$ on classes.

Take the image $I$ of (6) at a point, with unrestricted spinor
momenta. As in the [point comparison](constrained.md#the-point-modules),
use auxiliary half-densities on the spinors. These actions,
including the projective operators, commute with $d_g$, preserve
the local low grades and commute with Laurent extraction.
Translations have the same properties. Thus $I$ and the kernel
of (6) are stable under the adjoint translation and projective
operators. The [Koszul splitting](triple.md#the-two-transport-images-before-projection)
applies with at least fifteen skew letters on the input and
sixteen on the local side. It preserves the image inclusion
and the surjection onto that image after integration with
vector spectators. One may restrict to finite pole sets and
bounded orders throughout this point argument and then take
their union. Consequently integrated classes in $I$ lift by
signed shifted gauge cocycles, and their inclusions remain
injective on the outgoing restrictions as well.

We claim that the fifth integrated transport group of $I$
vanishes at determinant ten. Here it matters that the local
test uses **only outgoing rank** at five.

First consider $H^{15}(\mathcal Q)$ itself. Filter by mean
grade and open spatial degree as in the
[local gauge calculation](ten-grade.md#the-gauge-calculation).
On the associated grades there is no torsion at the gauge
positions with fifteen, sixteen or seventeen skew letters,
since high root torsion uses at least nineteen. Each surviving
class has a [full gauge-closed lift](source-grade.md#the-primitive-at-five)
on the single-axis first jets, including the active singletons,
with zero spinor momentum, all old current jets, and the
corresponding power of the local parameter. Indeed splitting
vanishes on the first jets and the entire old currents are
gauge closed. These lifts in the middle and the preceding
position exclude losses by outgoing or incoming differentials
of the grade filtration. The two prescribed grades select a
direct summand on each mean grade. In open degree the
[single-axis comparison](axis-local.md#the-local-subcomplex)
identifies the terms with the open factor and all old current
jets. Nonlinear transport lowers the open degree or acts on
those currents with their full Lie derivatives.

Use the [passive test](ten-grade.md#transport-with-all-current-derivatives)
in vector Lie weight, the sum of the Taylor orders minus vector
count. At vector degree five only strict weight five survives.
There are ten open letters, three old $D$ and no fourth trace.
On the strict quadratic cohomology $K_j^*$ the differential
raising Lie weight by one is the action of a quadratic field.
Its outgoing arrow on the ambient group is injective.
In fact on the indicated graded open factors polarize the three
currents and freeze the orders on two of them. With $T_m$ the
two-form of type $(m,1)$, the remaining arrow is
$$
                 K_5^*\otimes T_m\longrightarrow
                         K_6^*\otimes T_{m-1},\qquad T_0=0 .
$$
The [ranks](ten-grade.log) on the three possible open types give
$102$ weights, middle multiplicity $432$ and outgoing rank $432$.
This proves injection on each such graded piece and hence on
the entire ambient quadratic restriction, by the finite
filtrations and averaging. It does not require a lift of an
incoming active primitive.

For $I$ use the induced filtration in vector Lie weight. At fixed
weight the differential is the vector bracket and the linear
action alone. For the strict arguments this is the bracket
complex tensored with the coefficient, followed by taking
linear invariants. The inclusion after removing translations
is injective as proved above. Exactness of linear invariants
on the finite-dimensional types therefore gives an injection
on this passive page, both at the middle and at the outgoing
restriction. The positive linear cohomology terms use the same
linear invariants and have no ambient middle at five. Thus all
passive exclusions apply to $I$ and its remaining outgoing arrow
is injective by the ambient injection. This proves the claim.
In particular no assumption on a splitting into currents of
the image $I$ is needed.

## Keeping four unchanged through seven

Continue with the adjusted variable of (3) after removal of $M$.
Denote the original shifted source and preimage by
$\mathcal A,\mathcal U$, and the adjusted ones by
$\mathcal A',\mathcal U'$. By (1) the fifth equation and
the sixth outgoing equation give
$$
 \mathbb D_g\mathcal U'_5=0,\qquad
 \mathbb D_X[\mathcal U'_5]=-[\mathcal A'_6].
$$
Here $\mathcal A'_6$ is a shifted gauge cocycle since the
fifth free source is transport closed. Its image under (6) is
zero. Indeed the [six-vector pole choice](contact-match.md#six-vectors)
subtracts from $Y_{A,6}-d_g L_\infty B_{A,6}$ a gauge
differential of a regular local term and the transport of
the fifth pole. The result has one grade at most six.
Every fifth source pole is low in this sense: it has one
[whole small pair](finite-pair.md#arbitrary-tenth-bracket-and-the-old-metric-replacements).
The same holds for the added six-to-four hexagon and the
fifth adjustment $\mathcal P(U_4-J_2(5)^{(1)})$. Their
poles and the transport of those poles are low even at signed
parameter orders. Hence the assertion applies to the adjusted
source as well.

It follows that $\pi[\mathcal U'_5]$ is transport closed in
$I$. By the vanishing just proved, lift its primitive with the
sign of $-d_X$ to a signed shifted gauge cocycle at four.
Subtract its full $\mathbb D$ from the preimage. This leaves
the fourth entry unchanged and makes $\pi[\mathcal U'_5]=0$.
Subtract the actual boundary on its evaluation with the two
higher partners. This is allowed since the signed projection
is still in force.

Undo the fifth adjustment on the variable and source together.
Make the pole moves of the [complete source](simultaneous-seven.md#the-complete-source)
and of its preimage. In the regular rational component of the
latter at five one now has
$$
      Y_{U,5}-d_g L_\infty B_{U,5}
               -d_X L_\infty B_{U,4}-L_\infty B_{A,5}.
$$
The last two terms are low, as is the change from undoing the
adjustment. Thus its gauge class in the high quotient is zero.
At four the rational component is already low by the same
whole-pair test. A gauge primitive at **five**, extended by a
regular Taylor polynomial, gives a change by $\mathbb D(0,W)$
eliminating the high part through five. It preserves evaluation
and does not change the fourth entry.

Finally perform the [constrained comparison from six](constrained.md#through-six).
Fill the seventh evaluation, correct the image of the seventh
error by a gauge cocycle at six in the unconstrained kernel,
and use its local gauge correction at seven. The high quotient
now has the outgoing equation at seven for the sixth entry.
Lift each local transport primitive at five by the full
gauge-closed first jets just described and retain its transport
at six. The remaining gauge changes start at six. This keeps
the preimage through four fixed and gives the constrained
equations through seven, including the evaluation-kernel
gauge cocycle $D_7$ there. At four the ordinary paired
contraction is exact by the [finite-pair rule](finite-pair.md).
At five through seven keep the whole ordered contraction
$G(\mathcal U)-V$ of the [simultaneous equations](simultaneous-seven.md#the-two-evaluation-kernels),
with the eighth-row tree included once in the source.
No vanishing of that contraction or of $D_7$ is asserted.
