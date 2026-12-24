# A paired error at the seventh vector

Use the [joint calculation](../twelve/joint.md) with pure trace
kernel $K$ at determinant twelve and spinor evaluation kernel $K_S$
at determinant eleven modulo $m-l\ge7$. Let $B$ take two spinors to
zero, $G$ take four to two, with subscript $j$ denoting the term
adding $j$ vector arguments. We keep the full simplex operator with
its left sign.

## Hypotheses

Let $M$ be a space of point coefficients at determinant ten with
four paired spinors and **fourteen** positive skew letters. A
shifted resolution may be used, with fourteen then counting
the effective skew degree. Its contact must have the same
degree and identities. Keep total momentum free. The following
hypotheses suffice.

1. $M$ consists of gauge cocycles in a point complex with
   four-spinor contact $G$. This includes complexes mapping to
   paired coefficients modulo a gauge and transport subcomplex
   killed by every $G_j$. Require $G_j$ to land in $K_S$ and
   $BG=0$ on the complex, including gauge primitives. For instance
   one may use the [paired projections](nine-high.md#a-finite-quotient-before-the-paired-contact)
   before taking the contact.
2. $M$ is stable under translations and positive vector fields,
   using [half-densities](../spin-ten/endpoint.md#the-image-at-a-point)
   for each spinor when allowing nonzero divergence. In that
   extension the same identities hold. In particular
   $d_SG+Gd_X=0$ on $M$. Take $M$ inside an invariant subquotient
   of the ordinary jet coefficients, with their translation and
   adjoint projective actions.
3. For each spatial type $\mu$ in the gauge classes of $M$
   modulo translations require
   $$
       \mu_1\le7\quad\text{or}\quad\mu_3\le5
       \quad\text{or}\quad(\mu_3=6,\ \mu_4\le4).
   $$
   These are the [determinant-ten tests](ten-grade.md#transport-with-all-current-derivatives).
   In particular $\mu_2\le5$ suffices.

One may take any translation and positive-field submodule of
the gauge cycles and divide by its intersection with the gauge
boundaries. Use the inverse image of this intersection on gauge
primitives. The actions in hypothesis 2 are required on these
spaces as well. All arguments work on increasing unions of
invariant spaces finite in each spatial degree, by restricting
to the finite inputs and taking the union.

Let $R\in K^{29}$ and $E\in K_S^{27}$ have derivative weights
$60+h,55+h$ at $h$ vectors, counting the two spinors in the
second total degree. Suppose
$$
      dR=-BE,\qquad d_SE=G_0 D_7\qquad (h\le7),                 \tag{1}
$$
where $D_7$ has seven vectors with coefficients in $M$,
$50+7$ derivatives and no lower components. Lower cochains
of the respective degrees may be used in boundaries. In addition
to the changes by a pure and a spinor boundary, one may subtract
$G D_6$ from $E$ with $D_6$ of the same point type at six vectors.
This does not change $R$ and replaces $D_7$ by $D_7+d_X D_6$.
The two terms $G_0 D_6,G_1 D_6$ are both included. One can make
$R,E$ zero through six. At seven there is the corrected projection
(5) below. If it is transport closed, it is transport exact.

This is an endpoint theorem. It does not assume the seventh
error is a gauge boundary in $K_S$. It does require closure of
the corrected metric projection, as in the two-term assertion.

## The two transport images before projection

All point gauge degrees below count only skew letters. The
[translation calculation](../#why-integration-costs-no-additional-gauge-degrees)
and its [spinor version](../twelve/joint.md#the-last-spinor-error)
apply to $M$. In the squared norm of a spinor jet of degree $r$
the factorial is $(r+2)!$ as there. On the four spinors the
constant shift of the commutator of the adjoint projective
operator with translation is positive. In particular the
translation Koszul estimate still holds, starting already at
fourteen skew derivatives. Every subquotient preserved by both
actions has a translation-equivariant splitting. Thus $M$ and
the point images used below are free over translations and
the indicated inclusions remain injective on integration with
vector spectators. For $K,K_S$ use the same gauge comparison
with integration as in the joint calculation.

First use the point image
$$
          I_G=\operatorname{im}(G_0:M\longrightarrow H^{19}(K_S)).
$$
Transport on $G_0$ is intertwined up to the gauge homotopy $G_1$.
For point coefficients this follows by inserting an arbitrary
scalar test on the old vertex as in the [point identity](../spin-ten/endpoint.md#the-image-at-a-point).
The differentiated contracted pair gives precisely the commutator
with the tangent operator, and the other two slots retain their
own half-density actions. The extra divergence on eliminating
the test is the same on both sides. The simplex fixes the sum
of the momenta on the cut, so the maps commute with translations.
Consequently $I_G$ is stable under all the auxiliary actions.

The map to $I_G$ kills every gauge boundary, since
$G_0d_gT=-d_g^S G_0T$. Its generators thus have types bounded
by those of the gauge classes in $M$ with one determinant
added. Indeed $G_0$ has five extra derivatives and is equivariant
with this determinant shift by the alternating simplex. At
determinant eleven the complementary vector weight is exactly
$(10-\mu_5,\ldots,10-\mu_1)$. The three alternatives in
hypothesis 3 give zero by the determinant-ten tests, including
the contributions with positive linear degree.
Filtering by generator degree gives zero seventh transport
cohomology on $I_G$.

By $d_S^2E=0$, the gauge class of $G_0D_7$ is transport closed
in this image. Extend $E$ by zero when taking the square. Lift
the seventh transport primitive to $G_0D_6$ and subtract $G D_6$
from $E$. The remaining right side in (1) is gauge exact in
$K_S$. Temporarily subtract a seventh gauge primitive from $E$
alone. This gives closure through seven, so the
[spinor calculation](../spin-eleven/#returning-to-all-vector-fields)
supplies a boundary through six. Discard the temporary seventh
term and apply the boundary change to the original pair,
including $-B Y$ in $R$ upon subtracting $d_S Y$ from $E$.
The result has $E_{h\le6}=0$,
$$
                 d_g^S E_7=G_0D_7,\qquad d_gR_7+d_XR_6=-B_0E_7 .
$$

Now take the point image
$$
 I_B=\{[B_0 V]\in H^{23}(K):
      V\in K_S^{18},\quad d_g^S V=G_0 D,\quad D\in M\}.
$$
It is well defined since $B_0G_0=0$. On a pair $(V,D)$ use the
vector action
$$
                  (d_X^S V-G_1 D,\ d_X D).
$$
Indeed $d_g^S(d_X^S V-G_1D)=G_0d_XD$ and
$$
     d_X B_0 V=-B_0(d_X^S V-G_1D)-d_g B_1 V
$$
by the one-vector exchange $B_1G_0+B_0G_1=0$. Thus the image
is stable also for the projective operators. It is an extension
of the old $B_0$ image on $H^{18}(K_S)$ by a quotient of
$\ker(G_0:M\to H^{19}(K_S))$. A gauge boundary $D=d_gT$
allows $V=-G_0T$ with $B_0V=0$. The quotient therefore factors
through gauge classes. The kernel is invariant under the
adjoint pair, so the generators of this quotient are bounded
by those in hypothesis 3. To lift integrated classes in the kernel,
first lift to this point kernel using split integration, then choose
a point solution for $V$. Any remaining homogeneous difference
comes from $H^{18}(K_S)$, also after integration. This proves
that the point image gives the full integrated image.

The old image uses the [previous tests](../twelve/joint.md#the-last-spinor-error).
For the new quotient add two determinants to the gauge types,
leaving the same complementary weights as above. The seventh
transport class of $B_0E_7$ is therefore exact in $I_B$,
using $d^2R=0$ for closure. Choose its primitive in the form
$B_0 V_6$ with $d_g^S V_6=G_0D_6$, with sign
$d_X[B_0 V_6]=-[B_0 E_7]$. Make the change
$$
   R\longmapsto R-B V_6,\qquad
   E\longmapsto E-d_S V_6+G D_6,\qquad
   D_7\longmapsto D_7-d_XD_6 .
$$
It keeps $E$ zero through six and makes $B_0 E_7$ gauge exact.
Add a temporary seventh gauge primitive to $R$ with sign
making it closed through seven. The [pure calculation](../twelve/joint.md#pure-exactness-through-six)
supplies a pure boundary through six. Discard the temporary
term before applying that boundary. This proves the asserted
reduction to seven.

## Universal operators on the paired error

In the ambient formal two-spinor complex project out $f\ge7$,
$L<17$ with $L=2a+m+l$ for $a$ old cycles, and open Lie
degree at least three at $L=17$. In the last exclusion one may
also remove cyclic Lie degrees above two. These are differential
subspaces on the last symbol by the
[last-level calculation](nine-spin.md#the-whole-last-level).
The projection to eleven metric factors of each $B_j$ vanishes
on the exclusions. At equality $L=17$ one needs no relative
order, five new skew actions and each old open path paired
with one new action. An open symmetric Lie product of degree
at least three then gives cyclic degree at least four.

The gauge cohomology of this ambient quotient vanishes in
degrees $17,18,19$. Above seventeen in $L$ first remove the
discarded high grades by the exact sequence. At skew degrees
$18,19,20$ their maximum $L$ on the splitting page is respectively
$13,15,15$ by the [count](triple-test.py). After the
[singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives)
the only $L\ge17$ survivor in the three middle degrees is one
triple with eight metric factors at $q=19,L=17$.
At exactly seventeen apply the whole last-level contraction
with seventeen in place of thirteen. The remaining exterior
singletons and relative momentum have total degree
$17-2a>0$ and the singleton multiplicity is at most five.
No $f\ge7$ term intervenes on this page.

There are translation-linear maps $J=J_0+J_1+\cdots$ from $M$
to the ambient quotient and $Z=Z_0+Z_1+\cdots$ to the pure metric
projection such that, in explicit vector degrees zero and one,
$$
       d_S J-Jd_X=G,\qquad dZ-Zd_X=\pi_{11} BJ .                 \tag{2}
$$
In these formulas $J,Z$ are both even. Here and below subscript
zero on $J$ denotes the zero-vector operator, unrelated to the
pure tenth insertion. We give the construction with free coefficient
jets to specify the transport assertion.

Choose homogeneous generators of $M$ over the translations,
equivariantly for the linear fields. A translation-linear operator
assigns to each such generator a point expression in the output
jets and the explicit vector jets. Total translation acts on all
these jets. Equivalently multiply by a free dual coefficient,
integrate, and move all derivatives off that coefficient by
parts. To see the induced differential, expand the point
transport of a generator in translates of generators and use
its negative adjoint on the dual coefficient. The no-derivative
transport cancels by parts. This is precisely $d_{\rm out} L-Ld_X$
for an even operator $L$, and uses the graded plus sign for an
odd one. Squaring gives zero by the two representation laws.
The point formula on the contracted flags gives this same
operator differential for $G$ and $B$. Only divergence-free
fields are used for (2).

At zero explicit vectors choose $J_0$ on each generator by gauge
vanishing in degree nineteen. At one solve
$$
             d_g^S J_1=G_1-d_X^S J_0+J_0d_X
$$
by vanishing in degree eighteen, using $d_SG+Gd_X=0$.
At two the next equation has a solution by vanishing in degree
seventeen. Thus $\pi_{11} BJ$ is closed through two by exchange.

On the pure gauge page at eleven metric factors the sole degree
is twenty-two, with the full jets of eleven closed two-forms.
The total order of $BJ$ minus the fourteen skew arguments of
$M$ is nine. Hence the only possible obstruction to (2) has
one explicit vector, with two available for its outgoing test.
Filter the operator calculation by the derivative degree of
the input generators. A higher vector Taylor action on an input
generator can only produce translates of strictly smaller
generators. Thus at each step the lower-degree equations already
solved remove this term. Only the linear dual action on the
chosen generator and the full two-form action remain.
At spatial derivative degree $r$ the generator has $r$ ordinary
indices. Its dual contributes only upper slots. The two contacts
supply ten new derivatives, so the determinant exponent left
after these dual indices is two.

Use the [rank-four contraction](../marked-scaling.md#point-assertion)
as in the [ordered operator proof](nine-high.md#primitive-and-projected-image).
With $v$ vertical ghosts and $b$ vertical upper slots the base
weight is $10(2+v+b)>0$. The complement has codimension three,
so the required point group in degree one is zero. This proves
the second equation of (2). The construction is performed
successively in generator degree, finite for each output
weight. It also proves uniqueness on the gauge projection in
degree zero by the same contraction.

## The projected triple

On the point data at seven write $A=R_7$, $V=E_7$ and $D=D_7$.
They satisfy
$$
              d_g A=-B_0V,\qquad d_g^S V=G_0 D .                 \tag{3}
$$
Choose an ambient $U$ with
$$
                       d_g^S U=V-J_0D .                         \tag{4}
$$
This uses the degree-eighteen vanishing above. The corrected
metric projection is
$$
                   \pi_{11}(A-B_0 U)+Z_0 D .                    \tag{5}
$$
Its gauge derivative vanishes by (2) and (3). Changing $U$
alters (5) by a gauge boundary from twenty-one skew letters,
zero at eleven metric factors. The same count kills pair
boundaries $(d_g C+B_0Y,d_g^S Y,0)$.

For the vector action on (3) use
$$
        (A',V',D')=(d_X A+B_1 V,\ d_X^S V-G_1D,\ d_XD).
$$
It preserves (3) by the one-vector contact identities. In (4)
one may take $U'=-d_X^S U-J_1D$ by (2). In (5) the result
equals the transport of (5) since the difference is
$\pi_{11}d_g(-B_1U)+d_g Z_1D$, zero by skew count.
This proves transport equivariance for divergence-free
fields. At a point the same computation gives the vector action
on the output, taking the one explicit vector as a positive
jet. The map commutes with translations by construction.

## Gauge boundaries and the point image

For a gauge primitive $T$ of thirteen skew letters take the
triple
$$
                       (0,-G_0T,d_gT).
$$
It satisfies (3). Under a vector action this gives
$$
  (B_0G_1T,\ G_0d_XT+d_g^S G_1T,\ -d_gd_XT),
$$
by both contact identities. This is the triple on $-d_XT$
plus the pair boundary of $G_1T$. Thus (5) on these triples
gives a translation-linear equivariant operator on the free
primitive $T$, with the graded sign for its odd degree.
No section on gauge boundaries need be equivariant. This
operator is zero by the degree-zero rank-four argument:
its target consists of eleven closed two-forms, its input
generators give only dual upper slots, and the remaining
determinant exponent is two. In particular (5) factors modulo
gauge boundaries of the paired error, with the simultaneous
change in $V$ displayed above.

For $D=0$ the image of (5) is the [old image](../twelve/joint.md#the-corrected-metric-projection).
The possible $D$ in (3) form a point submodule of $M$. It
is the kernel on $\ker(G_0:M\to H^{19}(K_S))$ of the induced
$B_0V$ in $H^{23}(K)$ modulo the old $B_0H^{18}(K_S)$.
Both kernel inclusions split over translations by the auxiliary
adjoints, using the vector action on (3). It follows, just as
for $I_B$, that the point image gives every integrated value
of (5). Its quotient by the old image is a quotient of the
gauge classes of the permitted $D$ with two determinants added.
Indeed two choices for the same $D$ differ by an old pair
and the preceding calculation kills all the gauges on $D$.

The map (5) need only be equivariant for divergence-free
fields. To get the required splitting after integration,
enlarge its point image by all positive vector fields on the
metric side. Commuting a translation through a positive field
gives a translation or a positive field, so the enlarged image
is translation stable. Order products with the divergence-free
fields on the right by the enveloping algebra filtration. The
remaining operators are linear fields and
$$
                     f(z) z^i\partial_{z^i}
$$
for homogeneous $f$ of degree $k>0$, contracting the spatial slot.
Indeed their divergence is $(5+k)f$. These operators act on
derivative symbols by the dual of a horizontal strip of size $k$
and hence only delete boxes.

For the generator bound commute translations to the left. The
commutator has one lower Taylor degree, so induction on the
positive Taylor excess and length of the product reduces to
ordered products on generators of the original image. Each
rightmost divergence-free operator takes a generator into this
image. Express the result in translates of generators before
applying further operators. Commutators with translations now
have lower degree, and the remaining terms use fewer operators.
Linear fields use only linear equivariance. The old image was
already stable for arbitrary vector fields.

Consequently every new generator modulo the old image has
spatial type contained in $\mu+(2,2,2,2,2)$ for one of the
gauge types in hypothesis 3. At determinant twelve the signed
vector weight is at least $(10-\mu_5,\ldots,10-\mu_1)$
componentwise and its first entry is at most twelve. By the
[width-twelve test](width.md) the seventh transport group
vanishes on every such type, including all contributions
with linear fields. The old image has the tests in the joint
calculation. The enlarged image admits the projective adjoint
splitting and therefore injects after integration, also at eight
vector slots. Filtering by generator degree gives zero seventh
transport cohomology there. Consequently a transport-closed
value of (5) is a transport boundary. The primitive lies in
the metric coefficient. No lifting back to point triples is
needed.

Run the support checks from this directory with
~~~sh
python3 -IB triple-test.py | cmp - triple-test.log
~~~
