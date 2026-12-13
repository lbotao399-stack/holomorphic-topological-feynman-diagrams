# Second order in the fourth Chern coupling

Let $J$ be the [completed degree-five curvature vertex](../README.md)
with its [density lift](../density.md). In the flat translation-invariant
local potential theory there exists an invariant full-wedge local
functional $K$ of ordinary degree seven such that
$$
 Q_g K=-\tfrac12\{J,J\}.
$$
This holds over formal power series in the cubic coupling $g$.
In particular the [nonzero eight-input evaluation](../README.md#the-eight-input-self-bracket-and-the-two-loop-detector)
does not obstruct continuation to second order. The result gives
existence of a primitive, without computing its coefficients.

A separate result used below is
$$
 H^\bullet_{\rm GF}(E(5|10))_{5}=0 .
$$
The subscript denotes principal weight, and these are ordinary
absolute jet cochains at unit coupling, including translations and
linear fields. The argument uses the ideas of the
[decomposable-cone calculation](../even-weights/cone.md), with the
translations retained. This changes both the planar algebra and
the support calculation.

## 1. Puncture the ten-dimensional space of constant two-forms

Use odd divergence-free vectors $X$, even closed two-forms $F$, both
of ordinary degree one, and write $X_j,F_j$ for their Taylor terms
of order $j$. At unit coupling
$$
 QX=-X\cdot\partial X+*(F\wedge F)/2,\qquad QF=-\mathcal L_X F .
$$
Here the star identifies a four-form with a vector using the fixed
volume. Let $f=F_0$. Localize over the ten basic open sets where one
coordinate of $f$ is invertible, with the alternating Čech differential.
Extend $Q$ by the derivation rule. Use auxiliary degree equal to
ordinary degree plus principal weight. Its values on $X_j,F_j$ are
$2j-1,2j$, respectively. Thus $f$ and its inverse coordinates cost
zero. Although $X_0$ costs $-1$, at most five such letters occur.

Count all letters except $f$, adding the Čech degree to the count.
The parts of the differential shift it by $-1,0,1,2$. Equivalently
filter by this count plus the total auxiliary and Čech cochain degree,
so the shifts are $0,1,2,3$. These filtrations are finite in each total
degree. The first differential is
$$
 \delta=\sum_i v^i\frac{\partial}{\partial X_0^i},\qquad
 v=*(f\wedge f)/2 .
$$
On a chart with $f_{12}\ne0$, elementary block elimination splits off
the first skew pair, leaving a transverse three-by-three skew block.
Its three entries are independent polynomial coordinates over the
other seven localized coordinates. In this frame $v$ has just three
components, those entries times units. This Koszul cohomology therefore
sets the transverse block to zero and retains two planar translation
variables. The resulting base $U$ is the rank-two orbit of
decomposable nonzero forms. There are no residual transverse
translation variables.

The next, count-preserving, differential on this row is linear in
the positive Taylor slots. At $f=dp\wedge dq'$ in plane coordinates
$p,q'$, the maps on inputs are
$$
 X_{j+1}\longmapsto d\iota_X f\quad\text{in }F_j,\qquad
 F_j\longmapsto *(f\wedge F)\quad\text{in }X_j,\qquad j\ge1 .
$$
As in the [vertical computation](../even-weights/cone.md#vanishing-over-the-punctured-cone-at-weight-fifteen),
the kernel on vectors consists of plane Hamiltonian fields plus
transversely divergence-free fields. The latter are exactly the images
from forms, by taking a transverse primitive against the transverse
volume and applying the full exterior derivative. A closed form with
no two-transverse component has a primitive with only planar components
after subtracting an exact one-form. This is $\iota_X f$ for a
planar-valued vector whose divergence can be corrected in one
transverse coordinate. This accounts for all positive form slots.
At order one **do not** restrict to the stabilizer beforehand. The
linear vector quotient retains seven tangent directions of the
orbit as well as $\mathfrak{sl}_2$. The planar Hamiltonian algebra
also includes its two constant fields. On each affine intersection
these operations compute cohomology on sections by constant rank.

### The induced differential and the changes of frame

The following filtered comparison specifies the next differential,
including corrections from the Koszul step. Choose a regular moving
frame $g(f)\in SL_5$ on a chart of $U$ carrying the reference two-form
to $f$. Such frames exist by the block elimination just used, adjusting
the determinant in a transverse direction. In this paragraph $g(f)$
denotes the frame, unrelated to the cubic coupling. Let $x$ denote
the universal planar Hamiltonian field, including translations, in
the fixed frame. Map the localized cochain algebra to differential
forms on the chart tensored with the planar Chevalley–Eilenberg
complex by substituting
$$
 F(z)=f,\qquad
 X(z)=(dg)g^{-1}z + g\,x(g^{-1}z).
$$
In the last term the field is extended by zero in the transverse
directions and is independent of the transverse coordinates.
This is a chain map to the sum of the de Rham and planar
differentials. Indeed $d((dg)g^{-1})=((dg)g^{-1})^2$. Differentiating
the transported field gives its mixed vector bracket with that linear
term. The derivative of $f$ is minus its Lie derivative by the linear
term, the planar field preserves it, and $f\wedge f=0$.

Count each planar letter and each base differential once. The map is
filtered, and after the first two differentials above it gives an
isomorphism locally. On the linear quotient the seven remaining
orbit directions map isomorphically to the seven base differentials,
by differentiating the frame identity. All remaining vertical
letters restrict to the planar ones. In particular the differential
at count shift one is locally the de Rham plus planar differential.
This comparison uses the actual differential through the page in
question. Simply setting the transverse equations to zero in every
term before taking the Koszul cohomology would need further justification.

These descriptions suffice globally. The ideal generated by the
images of base functions under the internal differential on this
page is intrinsic. Locally it is the ideal of base differentials.
Filter by its powers plus Čech degree. The vertical cohomology is
the planar cohomology tensored with base forms. At each point the
stabilizer acts through its $SL_2$ factor on the planar letters.
Indeed the transverse block and the shear into the transverse
directions disappear in the linear quotient. The infinitesimal
$\mathfrak{sl}_2$ action on cohomology is zero by insertion of the
linear fields, and the stabilizer is connected. The vertical
cohomology bundle is consequently equivariantly constant. The next
differential is ordinary de Rham plus Čech on this bundle, by the
local frame formula. Terms in a change of frame involving $dg$ vanish
on the associated vertical fibre. The separated filtration has
horizontal range zero through seven and bounded Čech degree.

Contraction with the Euler vector of fibrewise scaling $f\mapsto t^{-1}f$
on the cone contracts the de Rham factor at nonzero weight. It
commutes with restrictions on the charts. To evaluate the remaining
weight on the planar cohomology, compensate the scaling by the
inverse of $\operatorname{diag}(t^{1/2}I_2,t^{-1/3}I_3)$, on a
sixth-root cover. A planar order-$j$ field then contributes
$t^{2j-2+(j-1)/2}$, including $j=0$. Thus principal weight five
requires $\sum(j-1)=2$ on the planar fields.

### Planar calculation

The Hamiltonian for an order-$j$ vector is a binary form of degree
$j+1$, modulo constants. Take the linear $\mathfrak{sl}_2$ cohomology
first by filtering by nonlinear and translation inputs. Its module
factor retains just the invariants, with the next differential the
relative one. There are at most two translations. For each count
$0,1,2$ of translations partition two plus that count by positive
$j-1$. In exterior products of the corresponding binary forms the
weight-zero minus weight-two multiplicities give precisely four
one-dimensional lines. In order of cochain degree the lists of
**Hamiltonian degrees** are
$$
 (3,3),\quad (1,3,4),\quad (1,1,3,3,4),\quad (1,1,3,3,3,3).
$$
The first arrow is nonzero since $\{p,(q')^4\}=4(q')^3$ pairs
with $p^3$. For the other arrow use the product of the alternating
pairing of the linears with the pairing of the bracket of the two
cubics against the quartic. Normalize the pairing on degree $n$
by $\langle p^{n-a}(q')^a,p^a(q')^{n-a}\rangle=(-1)^a/\binom na$.
On $p,q'$ and the four cubics in decreasing $p$ order the differential
gives, up to orientation, $2(9+9+9/2)=45$. Only pairs of cubics
contribute. Hence the relative and absolute planar cohomologies
vanish here. All the bounded comparisons above now give vanishing
of the punctured Čech total complex at principal weight five.

## 2. Cohomology at the origin

Taking Čech cohomology first over the **free** ten-coordinate space
gives the original complex in degree zero and a row in degree nine.
Indeed Laurent monomials with some but not all exponents negative
have a contractible Čech complex by using a nonnegative coordinate.
All ten exponents negative give the top row. Pairing by the coefficient
of the inverse product of the coordinates gives, in degree $-10-b$,
the dual of the full symmetric power of order $b$ in $f$.
On polynomials in the skew dual variable $C$, use the differential
pairing. Multiplication by $f_{ij}$ is $\partial/\partial C^{ij}$
for $i<j$. Differentiation in $f_{ij}$ is $-C^{ij}$ by the Laurent
product rule. There is no Pfaffian condition on $C$.

In this top row first take linear $\mathfrak{sl}_5$ cohomology by
filtering by ordinary degree excluding linear slots. As in the
[relative calculation](../even-weights/support/README.md), the next
differential is the horizontal one on invariants. It suffices to
show this relative complex is acyclic. Let $n$ count translations,
and $m$ the other vector and form jets, excluding the linear fields
and the constant coefficients. At principal weight five these
positive jets have total weight $2n-5-b$, so $3\le n\le5$,
$0\le b\le2n-5$. In the following table $q=n+m-10-b$.

| $q$ | $n$ | $b$ | Positive letters |
|---:|---:|---:|---|
| $-8$ | 3 | 1 | none |
| $-7$ | 4 | 2 | $F_1$ |
| $-5$ | 5 | 2 | $F_1 X_2$ |
| $-4$ | 5 | 1 | $X_2^2$ |
| $-4$ | 5 | 2 | $F_1^3$ |
| $-3$ | 5 | 1 | $F_1^2 X_2$ |
| $-1$ | 5 | 0 | $F_1^3 X_2$ |
| $0$ | 5 | 0 | $F_1^5$ |

Each displayed type has multiplicity one, all others zero.
[five.py](five.py) partitions the total positive weight. Reversing
torus signs, include $\Lambda^n V^\vee$ and
$\operatorname{Sym}^b(\Lambda^2 V^\vee)$ together with the positive
jet characters $\operatorname{Sym}^j V\otimes V^\vee-
\operatorname{Sym}^{j-1}V$ and $\operatorname{Sym}^{j+1}V\otimes V-
\operatorname{Sym}^{j+2}V$. Use Newton's identities for the ordinary
or exterior powers, then Weyl alternation at the scalar weight given
by the common index sum divided by five.

For degree $-8$ contract three translations and $C$ into the volume,
normalized as their exterior product. The transport part of $Qf$
multiplies this expression by
$\sum_{i<j}X_0^a C^{ij} F_{a,ij}$,
where $F_{a,ij}=\partial_a F_{ij}(0)$. With $C^{45}=1$ and
$F=z_4 dz_4\wedge dz_5$ its coefficient on the first four ordered
translations is $-1$.

For the other three arrows factor out all five translations.
Write $Y^i_{ab}=\partial_a\partial_b X^i(0)$. Test only the part
preserving $b$ that replaces $Y^i_{ab}$ by
$*(F_a\wedge F_b)^i$ with $F_a=\partial_a F(0)$. All other terms
have different types for the target components tested. In the
following inputs $E_{ij}=e_i\wedge e_j$ and
$L_{ij}=z_i dz_i\wedge dz_j$. Repeated tensor indices are summed.

* In degree $-5$ use $Y^i_{ab} C^{ap}C^{bq}F_{p,iq}$. At
  $C=E_{12}+E_{34}$ and $F=L_{12}+L_{32}+L_{45}$ the differential
  gives $-1$ in the $b=2$ component.
* In degree $-4$ use $C^{ab}Y^i_{aj}Y^j_{bi}$. At $C=E_{15}$,
  $F=L_{12}+L_{34}$ and $Y^3_{55}=1$ the differential gives $2$.
* In degree $-1$ use
  $\epsilon^{acder}\epsilon^{bghkl}Y^i_{ab}F_{g,cd}F_{e,hi}F_{r,kl}$.
  At $F=\sum_{i=1}^5 L_{i,i+1}$ with cyclic labels it gives $-60$.

The signs in these last three tests take the differential on the
factor after removing the translation product. The signs do not
affect the ranks. The two arrows at the two-dimensional middle space
have rank one each and compose to zero by the relative differential.
This proves acyclicity of the top row. Since the punctured total
complex and the positive Čech row are both acyclic at weight five,
the degree-zero row, the original absolute complex, is also acyclic.

## 3. From the bracket to a local primitive

The [initial three vertices](../density.md#the-recursive-local-potential)
are invariant under the exact one-form shift even before imposing
vector transversality. Their Euler derivatives in $X$ and $\gamma$
are therefore invariant under the independent shifts of every
remaining potential. After integrating by parts to remove derivatives
from the varied slot, those remaining momenta are independent.
The polynomial Koszul complex on each momentum then expresses
these derivatives in $X$ and the field strengths $F=\partial\gamma$.
In addition the derivative in $\gamma$ has zero divergence by
the same Ward identity in the varied slot.

On strict restriction the density and divergence corrections
to $J$ have zero Euler derivatives in the two potential coordinates.
Indeed choose representatives in the ideal of the density
fluctuation and divergence and their jets. Their vector derivative
is a gradient modulo that ideal, and drops out against the
divergence-free potential derivative. Changing back to the canonical
coordinates $\mu,\gamma,\nu,\beta$ adds no term on restriction since
$\mu=X$ there and the scalar derivative vanishes. Thus the strict
bracket is an integrated field-strength cochain. It is closed by
Jacobi and $Q_g J=0$. The inclusion into potential symbols is
injective on densities in these arities by the
[total-momentum regular sequence](../../collaboration/current_complex/README.md#translation-descent-for-the-field-strength-cochain).

The bracket has ordinary degree eight. At order $g^s$ it has
potential count $w=1+2s$ and exponent $k=2+s$, hence integrated
principal weight $10k-5w=15$. At $g=1$ resolve holomorphic translations
as in the linked argument. The two invariant summands of the graph
class have absolute degrees and principal weights $(8,15)$ and
$(13,5)$. The latter vanishes by the calculation above.

The first summand vanishes after pullback to absolute potentials.
Indeed filter by potential count, then scalar count $b$, and
distinguish a polarized potential using the
[marked momentum](../even-weights/cone.md#consequences-for-the-entire-degree-ten-graph-class).
The transport Koszul calculation retains the five translations,
leaving $3-w-b$ further vectors. Thus the only candidate odd counts
are $w=1,3$. The $w-1$ other potentials and those remaining vectors
supply at most $2-b$ momenta. Scale an annihilated line. Removing
the translation product requires pole order
$k+1=(w+5)/2>w-b$, more than all available covector polarizations.
Hence the pulled-back class vanishes. Both comparisons commute with
the holomorphic translation insertions on field strengths.

This gives a degree-seven integrated potential primitive. Restore
the factor $g^{(w-1)/2}$ on each odd-count component, including the
primitive. The count-preserving and count-raising parts of the
differential agree at each coupling power, and all powers are
nonnegative. The [density homotopy](../density.md#the-kernel-of-restriction)
lifts the solution in the kernel of strict restriction at every
field arity. The signs and the factor $-1/2$ are then fixed by the
second-order classical master equation.

The result concerns the deformation order of $J$. It does not cancel
the measured two-loop graph. The next bracket $\{J,K\}$ would have
ordinary degree ten and integrated principal weight 25, precisely the
gradings of that graph. The [third-order calculation](../third-order/README.md) determines the
pairing on the graph cycle and proves its independence of $K$ there.

[Uniqueness at the prescribed weight](../weight-ten/README.md) · [Independent proof](../../../../notes/reviews/2026-12-13-curvature-square.md) · [Separate support calculation](../../../../notes/reviews/2026-12-13-weight-five.md)

[Exact calculation](five.py) · [Receipt](five.json)

~~~sh
python -B five.py | cmp - five.json
~~~
