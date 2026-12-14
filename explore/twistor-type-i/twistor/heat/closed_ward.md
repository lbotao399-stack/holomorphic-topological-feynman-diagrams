# The second sphere and all local data through degree zero

Use the regular minimal type-I complex, heat kernels and formal
couplings of the [compactified twistor construction](README.md),
with the defining trace on $\mathfrak{so}(8)$ and
$N=1/(8\pi^3)$. We keep unrestricted two-forms and arbitrarily
many moving scalar labels.

**Theorem.** There is a positive-length solution of the master
and transport equations whose entire part of topology degree
at most zero has local initial values at zero heat length.
The following list specifies every nonzero initial term
through degree zero.

* At degree $-2$ take the leading sphere $S$.
* At degree $-1$ take the leading open data $B$ and corrected
  sphere $R$ in the [single-chart choice](mixed_ward.md#a-version-adapted-to-a-single-affine-chart).
* At degree zero with open flags use the local mixed solution
  in that same choice.
* At degree zero with no open flags take the
  [joint quadratic](closed_pair.md#a-joint-local-primitive),
  the [geometric cubic](cubic_checks.md) relative to $Z_0$,
  and the holomorphic cubic below.

The holomorphic cubic uses only first and second variations in
a logarithmic scalar variable. Its terms with differentiated
scalar labels are essential to this representative, including
those induced by the divisor in the absence of physical scalars.
This gives a particular solution. Higher topology degrees in the
positive-length solution are determined here by a choice at
infinity. Their locality at zero remains open.

## The four-vector equation

Write $V$ for the physical vector, $\iota_V\Omega=\eta$,
$F=Z_0 Z_1$, $G=(1-\lambda F^2\phi)^{-1}$ and $U=GV$. Work
first in the chart $Z_0=1$ away from $z=Z_1=0$, with affine
holomorphic volume $dy$ and $\Omega=z^{-2}dy$. All holomorphic
derivatives below act on the full indicated products. Use
the [polarization and integration convention](mixed_ward.md#the-additional-disk).
Thus the odd vector slots alternate and their antiholomorphic
factors are retained in the reference order. A covector at a
slot denotes the holomorphic derivative on that slot. Products
of the symbols mean the corresponding multilinear differential
operators, modulo total derivatives under the integral.

Initially omit the holomorphic cubic. At heat length $L$ write
$C_L$ for the degree-zero pure closed sum, and $S_L,B_L,R_L$
for the forward negative-degree sums. By the
[three-vector argument](cubic_primitive.md#why-the-source-is-dolbeault-closed)
the remaining pure defect is
$$
 Q C_L+\{S_L,C_L\}^c_L+\tfrac12\{R_L,R_L\}^c_L
                 +\Delta^o_L B_L+\Delta^c_L S_L .                  \tag{1}
$$
Here the two last terms make one pair within a vertex at
the indicated heat time. In particular a bracket of two
interactions with open slots cannot give a further term.
Each would have at least two open flags while the bracket
removes only two in total.

At degree zero the pure graphs consist of a leading sphere
loop, an open disk loop, a tree on two $R$ vertices, or a tree
on one degree-zero pure insertion, with arbitrary leading
sphere trees attached. For a pure closed graph of loop
number $j$ the degree is $2j-2$ plus one per $R$ and two
per degree-zero insertion. A connected open part with no
external open flags already has at least one loop. At degree
zero it must be a single loop of disks, since a gauge cubic
would give positive excess valence. All ordinary unmarked
terms have limits by the [tree](forward.md), [pair](closed_pair.md),
[longer closed cycle](closed_uv.md) and [open cycle](polygons_uv.md)
estimates. Every nonempty attached branch of a shrinking marked
cycle gives zero by uniformity on smoothly convergent tests.
In a bracket one can put the heat edge on a smooth rooted tree
at one end. Hence the limit of (1) consists of local substitutions
and bare marked cycles. With four vectors the latter are just
the two boxes.

The lower pure defects vanish through three vectors. At this
degree transport of (1) can only attach leading sphere trees
to a pure defect, increasing its vector count. Consequently
its four-vector part is independent of $L$. At infinity
it is the four-vector part of $Q C_\infty$, hence closed
under the free Dolbeault differential. Indeed $Q^2=0$ and
the other part of $Q$ raises the vector count by replacing
a scalar. This reasoning includes every scalar multiplicity.

To extract the local representative, move all derivatives
off one vector slot. Both boxes have the combined exterior
wedge of the insertions, with the pure holomorphic derivative
symbols in centred frames. Their expressions in the first
chart involve only the holomorphic connection, hence
polynomials in $p=\partial\log(1+|y|^2)$ with holomorphic
coefficients. Explicitly the connection coefficients are
$-\delta_i^k p_j-\delta_j^k p_i$ and
$\partial_i p_j=-p_i p_j$. The geometric cubic has this
same property by its formula. The other terms at four slots
are holomorphic already. The quadratic insertion contributes
at most three slots in the local substitution. In particular
there are no fixed antiholomorphic forms multiplying these
four-slot coefficients.

The Dolbeault differential therefore differentiates only the
coefficients after subtracting the total derivative. Vary the
undifferentiated slot against test forms and take independent
holomorphic jets in the remaining slots. Since the three
$\bar\partial p_i$ form a basis, each coefficient has zero
derivative with respect to every $p_i$. This is a polynomial
identity by complexifying $y,\bar y$ as in the
[fixed-slot argument](cubic_primitive.md#a-polynomial-differential-on-the-coefficients).
One can thus evaluate at $p=0$ in the first chart. This step
concerns the local coefficient after taking the heat limit.
The metric in the heat operator stays fixed. The geometric
cubic and all its holomorphic derivatives vanish in this
evaluation. The box symbols reduce to ordinary affine
derivatives. We now solve that affine identity exactly.

## A local cubic with thirteen coefficients

Put $T=\log(z^2G)$, so $\partial T=2\,dz/z+\partial\log G$.
Only derivatives of $T$ occur after integration by parts. Removing
the Dolbeault part, the combined free and leading-sphere
differential acts by
$$
 dT=\lambda(\operatorname{div}U-U(T)),\qquad
 dU=-\lambda U^j\partial_j U .                                      \tag{2}
$$
Divergence here uses $dy$. Indeed the first expression is
$\lambda G\operatorname{div}_\Omega V$ by the scalar rule.
In the second, the change of $G$ cancels the divergence
terms in the sphere bracket, including derivatives on weighted
vectors, as in the [first sphere calculation](../../../physics/anomalies/ks-exchange/first_scalar.md#four-vectors).

Use three vector slots $U_0,U_1,U_2$ at covectors $k_0,k_1,k_2$,
then one or two slots of $T$ with covectors $k_3,k_4$ as needed.
For a string of three digits $abc$ define the multiplier
$U_0(k_a)U_1(k_b)U_2(k_c)$. Multiply it by
$\det(k_0,k_1,k_2)$ for one scalar and $\det(k_0,k_1,k_3)$
for two. Take the signed sum over the six vector permutations
and sum also over permutations of the scalar slots, relabelling
the vectors and all their momenta simultaneously. Divide this
sum by the stabilizer in the last column to count each signed
monomial once, using antisymmetry of the determinant. The
following coefficients multiply the resulting polarized
tensors, in units $N\lambda^3/384$ with density $dy$.

| Copies of $T$ | Digits | Coefficient | Stabilizer |
|---:|---|---:|---:|
|1|000|12|2|
|1|001|18|1|
|1|002|3|1|
|1|012|−26|6|
|1|021|44|2|
|1|100|24|1|
|1|120|−8|3|
|2|004|−6|1|
|2|104|−12|2|
|2|134|−9|1|
|2|140|3|1|
|2|141|3|1|
|2|144|−3|1|

Denote the two resulting sums without the common unit by
$I_1,I_2$. Use zero for all other subscripts. To obtain the
action on repeated inputs, divide $I_n$ by $3!\,n!$ before
substituting the three odd $U$ and $n$ even $T$ fields.
In the first part use
$\det(k_0,k_1,k_2)=-\det(k_0,k_1,k_3)$ by parts before
substituting any logarithm. In the second part both scalar
slots are already differentiated. Thus no branch of a logarithm
or integral of a multivalued expression is required.

## Tree and loop calculation

Use anomaly units $N\lambda^4/384$. Take four vector slots
$U_0,\ldots,U_3$ with covectors $k_0,\ldots,k_3$ and a
list $h$ of $n$ scalar covectors. Their total is zero.
Write $a_{ij}=U_i(k_j)$. For the boxes $n=0$. A permutation
of cycle type $\mu$ contributes the monomial
$\prod_i a_{i,\sigma(i)}$ to $T_\mu$, with coefficient one.
By the [unrestricted trace formula](closed_uv.md#unrestricted-four-vector-coefficient),
the open and closed boxes together give
$$
 \det(k_0,k_1,k_2)
 (40T_{22}+8T_4-40T_{1111}+24T_{211}-16T_{31}).                      \tag{3}
$$
Indeed the multiplier of the simplex mean is $192$,
and $192(28O+C)$ gives precisely these five coefficients.
Here $O$ and $C$ are the open and closed means in the trace
formula. The scalar dependence of the boxes has all been
absorbed into $U$.

For two external vectors $i,j$ let
$$
 E_{ij}(b)=a_{ij}\,U_j(b)k_i-a_{ji}\,U_i(b)k_j .
$$
To see the actual argument $b$, strip $-\lambda^2/2$ from
$R$. Its integrand in the chart is $e^{-T}S_0(U_i,U_j,G L)$
against $dy$, with $L$ the third physical vector. Vary instead
the third regular vector with respect to the affine volume,
so $GL=e^T u$ for $\iota_u dy=\eta$. The momentum of this
third slot before taking the variation occurs in
$E_{ij}/2$ by the alternating trace. Moving that derivative
off $e^T u$ gives $-(k_i+k_j)$ on the other slots or
$+\partial T$ from the density. The factors $e^T,e^{-T}$
cancel. Thus the Euler covector is $E_{ij}(b)/2$ with
$b=-(k_i+k_j)$ on the empty scalar list and $b=h_a$ on
a singleton. It vanishes for longer lists.

For each $j=1,2,3$ take the remaining indices $l<m$ other
than $0,j$. Assign $h$ to ordered left and right sublists
of length at most one, retaining every assignment of labels.
Use $b,b'$ given by the preceding rule on the two sides.
The contribution of the two corrected spheres is
$$
 12\sum_{j,\ \mathrm{assignments}}(-1)^{j-1}
 \det\left(E_{0j}(b),E_{lm}(b'), k_0+k_j+\sum_{\rm left}h_a\right).     \tag{4}
$$
The signs move the first pair to the front. The closed pairing
has coefficient $N/2$, so the overall factor in (4) follows
from $(N/2)(-\lambda^2/2)^2/4$. Each unordered partition of
the vectors is counted once. In particular the derivative in
the last column of (4) includes any scalar on the first side.

In the arguments of $I_n$ below retain the original order of
all unremoved vectors. Omitting slot $i$ is denoted by
$\widehat i$, and replacing $h_a$ by $h_a+k_i$ by $h^{a,i}$.
Using (2), the four-vector coefficient of the additional
cubic is the sum of
$$
\begin{aligned}
 &\sum_i (-1)^i a_{ii}\, I_{n+1}(\widehat i;h,k_i),\\
 &-\sum_{i,a}(-1)^i U_i(h_a)\, I_n(\widehat i;h^{a,i}),\\
 &\sum_{i<j}(-1)^{i+j}
 I_n([U_i,U_j],\widehat{i,j};h).
\end{aligned}                                                         \tag{5}
$$
Here $[U_i,U_j]=a_{ij}U_j-a_{ji}U_i$ has momentum $k_i+k_j$.
The first two signs insert the new vector first and then restore
the reference order. The last sign moves a pair to the front
and includes the minus in the vector rule. No extra factor of
$n$ occurs on polarized inputs.

**Polynomial certificate.** Equations (3), (4) and (5) add to
zero. All three vanish for $n>2$. For $n=0,1,2$ eliminate $k_3$
and expand by distributivity over the integers. The numbers
of nonzero terms after collecting the five separate summands
are as follows.

| $n$ | Boxes | Tree | Divergence | Scalar transport | Bracket | Sum after cancellation |
|---:|---:|---:|---:|---:|---:|---:|
|0|3744|13608|14220|0|0|0|
|1|0|31284|35820|60390|48888|0|
|2|0|26640|0|131634|128088|0|

The [finite proof](closed_ward.py) keeps $21+3n$ independent
variables, with no transverse restriction and no sampling.
It computes the three determinants by signed products, takes
the full permutation sums in (5) and checks the resulting
polynomial equality in each row. One can obtain the table of
thirteen coefficients by expanding each digit orbit separately
in (5) and solving the resulting linear equations with
negative (3) and (4) on the right. Only substitution of the
displayed integers is needed to check the solution. An
[independent calculation](../../../../notes/reviews/2026-12-14-second-sphere.md)
uses the ordinary unpolarized action, interior cubature and a
basis of 81 unrestricted vector tuples.

## Regularity and transport

At scalar multiplicity $s$ in the physical fields the action
has string power $R_{\rm pow}=s+3$ and six holomorphic
derivatives, counting normal covectors from the differentiated
background as derivatives. Indeed in regular variables
$U=z^2G u$ and $\partial T=2\,dz/z+\partial\log G$.
Expanding the three $U$ and all scalar factors gives densities
of the form
$$
 z^{6+2s-a}\,P((dz)^{\otimes a},\text{jets of }u,\phi)\,dy .
$$
Here $a$ counts the derivatives hitting powers of $z$ or the
fixed logarithm. The polynomial $P$ is an invariant contraction
with one determinant and three vector pairings. At most one
normal covector can enter the determinant, so $a\le4$. In the
second chart take the pullback of the first formula, including
its differentiated fields. The
[inversion calculation](../auxiliary/transport.md#spaces-preserved-by-inversion-and-by-contact)
preserves the same span with $p=m=3$, $D=6$. Thus in either
chart all powers of the local defining coordinate are at least
$2+2s$. The resulting holomorphic differential operator extends
over the missing codimension-two locus coefficientwise by
Hartogs in regular jet frames. The density used here has the
derivative on $T$ in both parts. No boundary value of an
undifferentiated logarithm has entered this extension.

Consequently the new cubic has zero Dolbeault variation, and
the three-vector identity is preserved. By (3)–(5) the four-slot
source vanishes on the first chart off the divisors. This
integrated assertion gives pointwise zero after moving derivatives
off one test slot. The coefficients of the latter identity are
smooth everywhere, which extends it over the compactification.
The lower identities then give zero defect at four slots at
all lengths. For greater vector counts there is no remaining
local substitution since the largest initial pure vertex has
three vector flags. Both marked cycles vanish in the limit
above four sites. Induction by the same tree transport proves
(1) in every arity. Adding a pure closed degree-zero vertex
does not change the mixed equation at that degree, since a
closed edge joining it to $B$ has positive total degree.

To make a single solution, at infinity use all the forward
coefficients through degree zero just computed and zero for
positive degrees. They are separately free-closed there, since
the heat pairs tend to zero. The
[inverse transport](forward.md#one-positive-length-solution-with-both-initial-values)
therefore produces a solution at every positive length.
For the finiteness check on an expanded connected graph, count
$b$ open components, $i$ loops within those components, $j$
loops after contracting them, $r$ corrected spheres, $v$ mixed
degree-zero vertices and $w$ pure degree-zero vertices.
The degree is
$$
                  b-2+i+2j+r+v+2w.
$$
This follows by charging one unit above a leading open vertex
for a mixed insertion and two above a leading sphere for a pure
one. At fixed degree this bounds the loop count and the number
of possible bivalent insertions. All other vertices have at
least three flags, so fixed external arity bounds their number
as well. The only possible loop at one site in a forward
degree-zero component is a leading tadpole, which vanishes.
An effective positive-degree vertex cannot feed back into
these degrees, since adding a tree on a leading vertex costs
nonnegative degree and making a cycle costs positive degree.
Thus inverse transport recovers the computed part exactly.
The distributional interpretation of the infinity data is
the one in the inverse transport proof, with each new contracted
flag paired against a smooth kernel.

The [integer receipt](closed_ward.json) can be reproduced with
Python FLINT.

~~~sh
python3 -B closed_ward.py | cmp - closed_ward.json
~~~
