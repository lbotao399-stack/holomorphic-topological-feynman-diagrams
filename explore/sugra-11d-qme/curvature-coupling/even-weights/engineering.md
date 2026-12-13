# The eight-derivative sector on all flat components

**Theorem in the twisted model.** Impose the
[residual rotation](physical.md) and the mass grading below. In the
flat translation-invariant local complex, the even, $SU(5)$-invariant
tree cohomology of densities of mass dimension eight and residual charge
zero is one-dimensional at nonzero cubic coupling. Over formal power
series in the cubic coupling it is free of rank one. Its generator is
the [completed fourth Chern form](../README.md). This includes
arbitrary component contractions and derivatives in the real and
antiholomorphic directions. Use finite jets at each arity, completion
in field degree and equivalence modulo total derivatives and tree
boundaries. Complexifying $SU(5)$ acts on holomorphic and
antiholomorphic translations by mutually dual representations.

Consequently, if a homogeneous supersymmetric eight-derivative
correction transfers to such a local cocycle with both gradings
preserved, its entire class is a scalar multiple of this one, possibly
zero. The result rules out extra ordinary degrees under these assumptions.
The scalar, the existence of a compatible interacting transfer and the
matching of its five-field coefficient to the physical action are
separate questions.

## Engineering dimensions before and after twisting

Use the common factor $1/(2\kappa_{11}^2)$ of the two-derivative
action. Give a derivative mass dimension one, the metric and three-form
components dimension zero, and the gravitino dimension $1/2$. The
gravitino kinetic term then has dimension two. The derivative of the
local supersymmetry parameter in its variation and the metric variation
fix the parameter's dimension at $-1/2$. The same applies to its ghost.
For the action and transformations see
[Haupt, Lukas and Stelle, (2.2), (2.5), (2.8)](https://arxiv.org/pdf/0810.2685#page=7).
In these units $\kappa_{11}^2$ has dimension $-9$. Strip the additional
coefficient of dimension $-6$ from the correction, as in their
[(2.9)–(2.13)](https://arxiv.org/pdf/0810.2685#page=8).
The operators $C\wedge X_8$ and $R^4$ each have dimension eight.
Throughout, mass dimension refers to the density before integrating
the eleven coordinates and after stripping these coefficients.

Use engineering dimension **plus half the ghost number** on physical
field coordinates. This fixes the constant pure spinor ghost used to
twist. A ghost-number-zero physical density retains its engineering
dimension. A homogeneous tree differential raises the combined degree
by $1/2$. The diffeomorphism parameter has dimension $-1$ from the
Lie derivative. The successive three-form parameters have dimensions
$-1,-2,-3$ from the gauge differential. Using the
[component identifications](physical.md#deriving-the-scalar-action)
gives the combined mass degrees
$$
   X^{0;0}:-1/2,\qquad
   \gamma^{0;0}:-1,\qquad
   \beta^{0;0}:-3/2,\qquad
   \nu^{0;0}:0 .
$$
The last follows from the divergence term in the density equation.
Each antiholomorphic or real form index adds $1/2$ since the component
differential uses one derivative of the preceding component. In
particular both metric components and all four three-form components
in [Raghavendran, Saberi and Williams, §1.4](https://arxiv.org/pdf/2111.03049#page=13)
have degree zero. Complementary components in either canonical pair
sum to $3/2$, consistent with a tree density of dimension two and a
differential of dimension $1/2$. The assignments are homogeneous
directly in the tree equations. For instance $X\partial X$ and
$(\partial\gamma)^2$ have dimension zero, $\partial\beta$ and
$X\partial\gamma$ have dimension $-1/2$, and $XX\partial\gamma$ has
dimension $-1$. The change $\beta'=\beta+X^a\gamma_a$ preserves it.
The cubic parameter $g$ is neutral in both gradings.

For a holomorphic full-wedge density write $D,w,k,h$ as in
[the residual rotation calculation](physical.md#integrated-charges).
There are $h=5k+D-2w$ derivatives. The six component indices give
three units of mass dimension, so at charge zero
$$
 h-\frac{D+w}{2}+3
 =5k+D-2w-\frac{D+w}{2}+3
 =3D-7,\qquad 2k=D+w-4 .
$$
Thus dimension two gives $D=3$ and dimension eight gives $D=5$.
At $D=5$ the three strict pieces with $w=1,3,5$ use $8,9,10$
holomorphic derivatives respectively. Their mass dimensions agree.

## Reduction of arbitrary components

Here is why assuming a full wedge on the input is unnecessary. Use
[the component Cartan comparison](../../collaboration/current_complex/README.md#smooth-representatives-of-one-loop-counterterms-at-the-source-weights)
with **constant coefficients**. We detail which exterior degrees
survive since the smooth de Rham contraction on position coefficients
is unavailable.

Resolve the eleven total derivatives with exterior generators carrying
mass degree $1/2$ each. Give each generator its derivative's rotation
weight minus five, namely $-7,-3,-5$ in the holomorphic,
antiholomorphic and real directions. The total differential has
bidegree $(1/2,5)$ in mass and residual charge. In positive polarized
arity, before strict restriction, the polynomial jets are free in the
total momentum by eliminating one independent momentum. Taking graded
symmetries preserves the resolution. Field-independent constants in
this resolution have mass at most $11/2$, below the three degrees
$15/2,8,17/2$ used for boundaries, classes and closure.

The five holomorphic Cartan insertions in $X,\beta'$ coordinates
remove constant vectors. The six remaining component insertions add
an index. Each insertion has exactly the two weights assigned to its
exterior generator. Exponentiating the sum of insertions times the
respective exterior contractions therefore preserves both gradings.
The Cartan identities remove the total-derivative differential, leaving
the absolute differential and untouched exterior generators. The
nonholomorphic one-letter Koszul complexes retain just the bottom
fields and their holomorphic jets. Indeed each complex uses the six
independent real and antiholomorphic momentum variables of its own
slot. Tensor their contractions before polarization symmetry. After
this, at the absolute level the density and divergence form a linear
acyclic pair with independent holomorphic momenta, leaving the strict
potential complex. In each linear comparison the other linear terms
are the holomorphic tree equations and the comparison is equivariant.
Equivalently take the one-letter cohomology by first removing the
six momentum variables, then passing to the quotient by the
density-divergence pair. The remaining tree terms raise arity, so the
comparison holds in the field-degree completion. Only eleven Cartan
insertions can ever act, hence each arity uses finitely many steps.

The linear $\mathfrak{sl}_5$ action on the strict absolute cohomology
is trivial by Cartan insertion of linear fields. Thus the exterior
factor must itself be invariant. If $l,r,t$ count the holomorphic,
antiholomorphic and real exterior generators, the two five-dimensional
exterior powers pair to an invariant just for $l=r$ or
$\{l,r\}=\{0,5\}$. Every surviving exterior invariant has multiplicity
one.

On the bottom cochain write $D$ for its ordinary degree **before**
the holomorphic insertions, $w$ for potential count and $h$ for
derivatives. An invariant has $h=5k+D-2w$. Both grading equations
are now
$$
 2h-D-w+l+r+t=16,\qquad
 5(D+w-2k)-7l-3r-5t=0 .
$$
Elimination gives $3(D-l)=8+r+2t$. This leaves exactly

| $(l,r,t)$ | $D$ | $k$ | Result |
|---|---:|---:|---|
| $(1,1,0)$ | 4 | $1+w/2$ | zero |
| $(4,4,0)$ | 8 | $w/2$ | zero |
| $(2,2,1)$ | 6 | $(1+w)/2$ | zero |
| $(0,5,1)$ | 5 | $(1+w)/2$ | zero |
| $(5,5,1)$ | 10 | $(w-1)/2$ | full wedge |

### Positive potential counts on the first four rows

Filter by potential count $w$, then on the count-preserving part by
the number $b$ of scalar potentials $\beta'$. On a diagonal
distinguish one free polarized potential and filter by ordinary
degree minus its momentum order, as in the
[marked-momentum argument](cone.md#consequences-for-the-entire-degree-ten-graph-class).
The leading differential is multiplication by the contraction of the
distinguished momentum with the five constant vectors, up to sign.
The polynomial Koszul cohomology uses all five constant vectors and
the distinguished slot at order zero.

This requires $D-w-b\ge5$, already impossible at $D=4,5$.
At $D=6$ only $w=1,b=0$ remains. At $D=8$ the only positive
possibilities are $w=2,b=0,1$. On pure jets the other slots supply
at most $D-b-6$ momentum covectors. Scale every direction of their
common kernel by the same scalar, fixing a complement. The remaining
vector polarizations cannot give poles, and the $w-b$ covector
polarizations give at most $w-b$ powers of a pole. Removing the five
constant vectors adds one to the determinant exponent required of the
remaining coefficient. Its required pole order is at least
$$
 (11-D+b)(k+1)>w-b
$$
in each of the three cases. Thus it vanishes. Pure solenoidal vector
jets span by the polynomial divisibility argument in
[translation descent](../../collaboration/current_complex/README.md#nonzero-absolute-arity-fifteen-projection).
The filtrations are finite in each ordinary degree and character.

### Vector cohomology at degree eight

At $w=0$ only $D=4,8$ need checking. Four vector momenta cannot give
the positive exponent at degree four by scaling an annihilated line.
The remaining question is absolute cohomology at $D=8,k=0$ of formal
divergence-free vector fields.

Filter by the number of slots other than linear fields. First take
$\mathfrak{sl}_5$ cohomology, leaving scalar linear-field cohomology
tensored with the horizontal invariants. This is the same semisimple
calculation as for [the support problem](cone.md#the-remaining-finite-support-calculation).
In a horizontal invariant let $p$ be the number of translations and
$s$ the number of vector jets of order $j\ge2$. The exponent zero gives
$p=\sum(j-1)\ge s$. The numbers of upper and lower indices agree,
so every invariant is a sum of pairings. Two translations contracted
with one symmetric derivative block vanish by alternation. Hence
$p\le s$, forcing $p=s$ and all higher jets quadratic. Each quadratic
jet receives one translation. The remaining indices pair by permutations.

Set $\theta^i_j=-\partial_j X^i(0)$ and
$A^i_j=X^a(0)\partial_a\partial_j X^i(0)$ in the vector differential.
Then $Q\theta+\theta^2=A$, with $A$ even and traceless. The horizontal
invariants just found are spanned by products of $\operatorname{tr}A^i$,
by the cycles of the permutation. All odd horizontal degrees vanish.
For the linear-field factor invariant alternating forms are represented
by products of traces of odd powers of $\theta$ starting with three.
Indeed the same contraction argument applies to linear matrices,
even traces vanish by cyclicity and $\operatorname{tr}\theta=0$.
Each odd trace is closed for the pure linear differential by cyclicity,
and an invariant boundary would have an invariant primitive by
averaging. Thus in total degree eight the only candidates are
$$
 \operatorname{tr}\theta^3\operatorname{tr}\theta^5,\qquad
 \operatorname{tr}A^4,\qquad (\operatorname{tr}A^2)^2 .
$$

For $j=2,3,4$ use the odd forms
$$
 T_j=j\int_0^1\operatorname{tr}\left[
 \theta\big(u A+(u^2-u)\theta^2\big)^{j-1}\right]du .
$$
Their differentials are $\operatorname{tr}A^j$, by differentiating
the trace of the $j$th power of $Q(u\theta)+(u\theta)^2$ in $u$
and using graded cyclicity. The terms with no horizontal slots are
$-\operatorname{tr}\theta^3/3$, $\operatorname{tr}\theta^5/10$,
$-\operatorname{tr}\theta^7/35$. The two purely horizontal candidates
are exact with primitives $T_4$ and $T_2\operatorname{tr}A^2$.

A possible linear product is represented to leading order by $T_2T_3$.
Its differential first gives
$\operatorname{tr}A^2\operatorname{tr}\theta^5/10$ at horizontal
degree four. The first factor evaluates to $-2$ on the two coordinate
translations followed by the two quadratic fields
$z_1^2\partial_2/2,z_2^2\partial_1/2$.
The alternating trace of degree five evaluates to $30$ on
$E_{12},E_{21},E_{13},E_{31},\operatorname{diag}(2,-1,-1,0,0)$.
Here $E_{ij}$ is the elementary matrix and the matrices are values
of $\theta$. There is no earlier incoming map to this tensor,
since horizontal degrees one, two and three vanish. The displayed
leading differential is therefore nonzero, excluding the remaining
candidate. This completes the degree-eight calculation.

## Identifying the surviving line

Only $(5,5,1)$ remains. Appending the six nonholomorphic exterior
generators to the holomorphic translation resolution and undoing
the six component insertions gives exactly the full wedge by the
exterior Leibniz rule. It is injective on cohomology since the
bottom inclusion above is a quasi-isomorphism on absolute cochains
and the exterior factor is retained. The holomorphic resolution
uses unrestricted potential and vector fields before taking the
strict quotient, so the same free-momentum argument applies.
The five holomorphic insertions lower degree ten to degree five.
Thus every remaining class is represented by a holomorphic
full-wedge density of degree five. The
[rigidity theorem](../rigidity/README.md) gives its dimension at
most one. Its nonzero generator has charge zero and dimension eight
by the grading calculation, hence realizes the bound.

This is a statement at first order in the deformation. It determines
the class of any compatible transfer up to normalization without
assuming a particular form of its fermionic or antifield terms.
It does not compute the physical normalization, prove nonvanishing
of that transfer or supply an equivalence between the interacting
physical and twisted theories.

[Charge, exterior-degree and transgression checks](engineering.py) ·
[Receipt](engineering.json)

~~~sh
python -B engineering.py | cmp - engineering.json
~~~
