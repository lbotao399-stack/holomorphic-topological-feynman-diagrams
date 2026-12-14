# Affine transport of the scalar recursion at every order

Use the [two flat prescriptions](README.md), with the same kernels
in each chart. There is a regular triangular transition on all
solutions over the [twistor primary class](../README.md#gluing-on-the-propagating-fields).
At each scalar multiplicity it translates the new coefficient by a
local polynomial calculated **only from lower multiplicities**. The
linear operation needed once in each finite sector is a right inverse
of the scalar differential on its image. The transitions compose,
including when a third compatible prescription is used, provided
one fixes these linear choices. In the first obstructed sector the
translation is precisely $-Q$ of the [mixed calculation](README.md#what-can-be-glued).

This is a statement about the integrated local equation. We do not
change the field transformation, identify the two off-shell contacts,
or construct a propagator at positive length. The transition acts
on the interactions. It is affine on each successive fibre of
choices, and can be nonlinear on the whole list of coefficients.

## Spaces preserved by inversion and by contact

Write $p$ for the number of odd labels, $m$ for the number of vectors
among them and $s$ for the number of scalar descendants. Write $R$ for
the exponent of $\lambda$. Take graded symmetric, gauge invariant local
cochains as in the [flat recursion](../../../physics/anomalies/ks-exchange/minimal.md).
Use regular fields $X,u,\phi$ with
$$
 X'=-z^2X,\qquad u'=z^4 J u,\qquad
 \phi'=z^4\phi,\qquad J=DP,\quad P(z,v)=(-1/z,v/z).
$$
The differential $d\phi=\operatorname{div}u$ commutes with this change
by the two-form rule. In each sector use the span of densities
$$
 z^{2R+p-m-a}\,T(e^{\otimes a},\text{field jets})\,dy,\qquad
 e=dz,\qquad D=3(R+1)-3s-2m.                                     \tag{1}
$$
Here $T$ is a constant $SL_3$-invariant tensor and $D$ counts field
derivatives plus the $a$ copies of the normal covector $e$.
The $SL_3$ condition includes the normal as a covector argument.
An empty degree gives the zero space. Take the quotient by total
derivatives, equivalently move derivatives off one designated label.
In the latter description the coefficients are unique by varying
that undifferentiated label against arbitrary jets of the others.
A derivative landing on a coefficient increments $a$ and reduces
the exponent by one. The linear differential increases $m,p$ by
one, decreases $s$ by one and increases $D$ by one.

For $p\ge2$ and $D\ge0$ the diagonal torus gives
$a\le(D-m)/3+m=R+1-s$. Thus $2R+p-m-a\ge R+p-m+s-1\ge0$
using $R\ge s-1+\lceil 2m/3\rceil$ and $m\le p$.
These spaces are finite dimensional and polynomial at the divisors.
The action and anomaly use $p=3,4$ respectively.

Write $C=P^*$ on these cochains in a common chart. In top field
derivative order, the transformed coefficient contributes
$(-1/z)^{2R+p-m-a}$, the field factors give
$(-1)^{p-m}z^{4m+2(p-m)+4s}$ and the volume gives $z^{-4}$.
The contractions give
$(\det J)^{-(D-m)/3}=z^{4(R+1-s-m)}$ since the covector
and vector excess is fixed. In that calculation one must use
$J^Te=z^{-2}e$ for each target normal. The resulting power
is $2R+p-m-a$, with sign $(-1)^a$. Every correction to this
linear jet rule replaces derivatives by the same number of
normal factors $e/z$, with constant invariant contractions.
Indeed differentiating a power of $z$ uses this rule, and
$$
 J^{-1}\partial J=-(e/z)I-\partial y\otimes(e/z)
$$
gives it for every Jacobian and inverse Jacobian, including on
derivative indices. Differentiating $e/z$ adds another such factor
with a minus sign. Induction on jets proves preservation of (1).
Since $P^2$ is a determinant-one fibre reflection fixing $e$,
$C^2=1$. In particular the split into signs on the associated graded
by field derivative order computes the actual dimensions for $C$.

Let $F$ denote the contact sum on the chart. With $b$ vertices and
$o,c$ open and closed edges, $3b=2o+2c+4$ and
$\sum R_i=R-o,\ \sum m_i=m+2c$. Consequently
$\sum(2R_i+3-m_i)=2R+4-m$. The derivative count in (1)
adds by the flat degree rule, and every derivative falling on a
power of $z$ again increases $a$ by one. In this calculation use
the full coefficient momentum at each site, including its transfers
in integration by parts. Thus $F$ maps the action spaces to the
anomaly spaces. The [order count](../../../physics/anomalies/ks-exchange/minimal.md#grading-finite-computation-and-cyclicity)
applies to arbitrary interactions in these spaces. Only the three
cubic types occur, and $D\ge0$ imposes the same lower bounds on their
string orders as in the flat count.

The identity $(d+D_I)(dI+F(I))=0$ of the
[flat Stokes proof](../../../physics/anomalies/ks-exchange/minimal.md#recursion-with-the-full-momentum-polynomial)
continues to hold. For a direct reduction take an even spectator
function at each ordinary vertex carrying its coefficient, with
the constant normal tensors left in the vertex. Apply the momentum
identity with those extra labels, then specialize the functions to
the powers in (1). This gives the full product rule also at a
rooted insertion. Such labels have no propagator or differential.
A divergence at a contracted vector still kills its own closed
edge. This also shows why a change of the scalar-free representative
by terms in the divergence ideal preserves every transverse equation.

## A local right inverse with the two signs

Write $\mathcal A_s,\mathcal E_s$ for the action and anomaly spaces
at scalar count $s$, keeping the string order and the gauge and closed
label counts fixed across $d$. Then
$$
 d\mathcal A_{s+1}=
 \begin{cases}
 \ker(\text{restriction to transverse vectors in }\mathcal E_0), &s=0,\\
 \ker(d\mid \mathcal E_s), &s>0 .
 \end{cases}                                                        \tag{2}
$$
This is true **inside** (1). To prove it filter by the total
number of derivatives on fields. In the top degree the symbol has
balanced momenta since a derivative on a coefficient lowers that
degree. Conversely a balanced polynomial identity removes this
order by integration by parts, using the designated undifferentiated
label. Thus the top differential is the ordinary Koszul differential
for the divergence symbols. At $s=0$ the vanishing condition gives
the transverse vanishing of the top polynomial by the compact
transverse wave test in the [primary proof](../README.md#gluing-on-the-propagating-fields).
At $s>0$ one has the polynomial cycle condition.

Strip the common coefficient power on $z\ne0$. The symbol calculation
with fixed $e\ne0$ holds for arbitrary $e$ by $SL_3$ covariance
and polynomiality. The [polynomial lift](../../../physics/anomalies/ks-exchange/koszul.md#explicit-polynomial-lift)
applies with the normal variables as spectators. Keep the degree
$a$ in them and impose all tensor invariances and label symmetries
by complete reducibility in finite dimension. This gives a primitive
with one fewer field derivative, the same $a$ and the same power
of $z$ since $p-m$ stays fixed. If these degrees admit no primitive,
the symbol is zero. Subtract the differential of this lift and
descend in field degree. This proves (2) without inverting a momentum
or using any pole. The same positive-scalar exactness applies to
$d$ on action terms, with two odd labels at the preceding step.

For each $s$ fix a linear map $h_s:\mathcal E_s\to\mathcal A_{s+1}$
with $dh_s=1$ on $d\mathcal A_{s+1}$ and $Ch_s=h_sC$.
One algorithm is to row reduce the matrix of $d$ separately in
each sign, keeping independent columns with their preimages, then
extend by zero on complementary rows in the same sign. All these
choices are made from $d,C$ alone, before specifying any solution.

## Moving a partial solution

On one chart compare $F$ with $G(I)=C F(CI)$, the other flat
operation expressed in the first variables. One may likewise
compare any prescriptions preserving the spaces, the consistency
identity and the primary base below. Fix an off-shell $I_0$ whose
transverse class solves **both** primary equations. The twistor
class has this property by primary gluing and transversality of
every internal vector. In particular one may take $I_0$ to be the
average of the regular chart representative and its pullback.
There is no equality of unrelated off-shell choices asserted here.

For a solution of the first prescription set $I'_0=I_0$ and use
$$
 \boxed{\displaystyle
 I'_{s+1}=I_{s+1}+
 h_s\big(F_s(I_0,\ldots,I_s)-G_s(I'_0,\ldots,I'_s)\big) .}            \tag{3}
$$
Here the subscript on a contact denotes its scalar count. No term
in the translation requires $I_{s+1}$ or $I'_{s+1}$. The initial
two contacts lie in the image in (2). At positive $s$ the consistency
identity in degree $s-1$ gives $dF_s=0$ once the lower equations
hold, because the rooted operation cannot contract a scalar. It gives
$dG_s=0$ for the transported tower by the same induction. Hence
$dI'_{s+1}=-G_s$ by (2). For the mixed two-vector equation at
$\lambda^2$, the prescribed primary makes the tree operation natural
and $G_0-F_0=dQ$ by the [box formula](README.md#exact-transition).
The sign of $Q$ is negative under $C$, so one can and below does fix
$h_0dQ=Q$.

To see exactly which freedom remains, define for any prescription
$$
 K_0=I_0,\qquad K_{s+1}=I_{s+1}+h_s F_s(I_0,\ldots,I_s).
$$
These triangular coordinates are invertible by successive subtraction.
On solutions the $K_{s+1}$ are arbitrary $d$-cycles, and conversely
any such choices give a solution by the same induction using (2).
The map (3) preserves all the $K$ coordinates. This proves inverse
and composition laws with a common choice of $h_s$ and describes
the effect of changing that choice by a triangular reparametrization.
In particular $CI$ for the second prescription has coordinates $CK$.
Thus the actual gluing condition $CI=I'$ is equivalent to taking
$CK=K$ at every step. Taking the averaged primary and all subsequent
$K$ zero constructs one such tower. Every chart then uses its unchanged
flat equation and all coefficients remain regular. Equations (2)–(3)
impose conditions on the local choices and require no second chart
solution as input.

## Mixed equations with arbitrarily many spectators

Keep two gauge labels paired by the metric and $n\ge2$ closed labels
at order $\lambda^n$. Let $m=0,1,2$ count vectors, so $s=n-m$.
These are the two-odd-label primitives, disks and mixed anomalies
respectively. The following table gives (negative, positive) dimensions
under $C$. The final column is the rank of $d$ from disks to anomalies,
also by sign.

| $n$ | Two odd labels | Disk | Anomaly | Rank from disks |
|---:|---:|---:|---:|---:|
| 2 | (1,0) | (5,4) | (8,9) | (4,4) |
| 3 | (1,0) | (6,6) | (23,28) | (5,6) |
| 4 | (1,0) | (6,6) | (30,40) | (5,6) |
| $\ge5$ | (1,0) | (6,6) | (30,42) | (5,6) |

Here is the application to actual transition coefficients. Work in
the intrinsic variables $V=z^2u,\ \Phi=z^2\phi,\ A=zX,\ B=zY$
on the overlap. Thus $d\Phi=\delta_V=\operatorname{div}V-2\ell(V)$
with $\ell=dz/z$. The entire ambiguity in solving the disk
differential at this order is one multiple of
$$
 Z_n=d\int B\,\ell\wedge\partial(\Phi^n/n!)\wedge\partial A .            \tag{4}
$$
Indeed the inner tensor belongs to (1), is alternating by parts in
$A,B$ and changes sign under $C$. After polarization the disk has
coefficient of $B$ equal to
$\ell\wedge\partial(\delta_V\prod_{i=1}^{n-1}\Phi_i)\wedge\partial A$.
At $(1,0,0)$ take all scalar labels constant one,
$V=\exp(v_1)\partial_{v_1}$ and $A=\exp(v_2)$. The coefficient
against $dy$ is one. This proves nonvanishing, and the kernel claim
follows by positive-scalar exactness and the first column.

To determine $h_s$ here without choosing arbitrary columns, require
that the negative part $(J-CJ)/2$ of the disk primitive $J$ give
zero in this single test. By (4) this normalization is possible,
unique on the image of $d$ and commutes with $C$. It keeps $Q$ at
$n=2$ because the scalar in $Q$ is differentiated. In particular for
a tower obeying (3) and $CI=I'$ the disk in this family must satisfy
$$
 I_{n-1}=-h_{n-2}F_{n-2}
$$
in its indicated string and label sector, with all lower
multiplicities as computed. Indeed its remaining coordinate
$K_{n-1}$ must be an invariant cycle, hence zero by (4).
This determines the disk recursively from the contacts up to
$n-2$ spectators. It does not fix other sectors such as the
sphere primitives independently of their lower choices.

### Why the finite test suffices

The intrinsic variables leave just the coefficient $z^{-a}$
in (1). This is an invertible triangular rewrite on the overlap
since differentiating any field weight supplies another $e/z$.
Now $D=m+3$. Invariants are spanned by one determinant of three
covectors and $m$ covector-vector pairings. For example, this follows
from the first fundamental theorem for $SL_3$ by pairing opposite
volume tensors and expanding their product as a determinant of
pairings. There are fewer than three vector labels here.

In the associated graded, use independent closed momenta and the
relative gauge momentum after eliminating the total. Gauge exchange
changes just the sign of the relative momentum. The other possible
covector is the normal. Symmetrizing commuting scalar labels kills a
monomial with two distinct such labels occurring only in the determinant,
by transposing those labels. Thus at most $m+1$ scalar labels carry
momentum in any surviving monomial. For each subset of scalar labels
with positive momentum degree, the component having exactly this
support is an independent multidegree block, with the label action
permuting the blocks. A symmetric polynomial on each orbit is specified
by its restriction to one block invariant under its stabilizer.
The inactive labels act trivially there. Therefore the dimensions
and signs stabilize when $n-m\ge m+1$. This argument applies to
the integrated associated graded, since each symmetric balanced
symbol lifts by averaging a representative and derivatives falling
on coefficients are lower order. The actual sign dimensions agree
by the filtration in (1). The rank column now follows for every
$n$ from (4).

### Exact matrix calculation

The [script](transport.py) and [receipt](transport.json) calculate the
table for $2\le n\le5$. No random testing is used. Move all derivatives
off $B$ and set $z=1,\ v=0$. This is injective on the anchored space
since field degree determines $a$ and hence the coefficient power.
Use every determinant and pairing above with covectors drawn from
the $n$ closed momenta, the first gauge momentum or the normal.
Alternate vectors and gauge labels and symmetrize scalars.
For gauge exchange replace the second gauge momentum by minus the
sum of the other momenta and the derivative on $z^{-a}$. If the
latter occurs $j$ times use the falling product
$\prod_{i=0}^{j-1}(-a-i)$ against $j$ normal factors. Expand the
result as an ordinary polynomial in all independent momenta and
polarizations. Integer elimination gives a basis with all determinant
relations already imposed.

For the derivative matrix insert $\delta_V$ in a scalar slot and
alternate the possible positions of the new vector. The $1/z$ in
$\ell$ is differentiated by the same falling rule. For inversion,
a target displacement $\xi$ from $(-1,0,0)$ pulls back to displacement
$\xi/(1-\xi_0)$ from $(1,0,0)$. A scalar wave pulls back in the jet
calculation to $\exp(k\cdot\xi/(1-\xi_0))$ and a vector wave to this
times
$$
 (1-\xi_0)\big(V-\xi e(V)\big).
$$
A pre-existing normal coefficient gives sign $(-1)^a$. For each
field retain $b$ derivative slots on the wave momentum, and send
$j$ others to the scalar power of $1-\xi_0$. Their coefficient is
$\prod_{r=0}^{j-1}(b+r)$ for a scalar or gauge wave and
$\prod_{r=0}^{j-1}(b-1+r)$ for a vector. At most one additional
derivative on a vector may hit $-\xi e(V)$, identifying that
derivative index with the vector index and supplying $-e(V)$.
Following these identifications leaves a factor three per closed
index cycle. This gives the full matrix of $C$.

The code checks $C^2=1$, $dC=Cd$, $d^2=0$ wherever defined,
the dimensions of both signs and the ranks of the two differentials
and of $d$ leaving the anomaly space. It also checks (4), the
normalization test and the complete identity $C\mathcal B-\mathcal B=dQ$
at $n=2$ in units $N/4$. The command uses the Python standard library.

~~~sh
python3 -B transport.py | cmp - transport.json
~~~
