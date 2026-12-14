# The full secondary bracket after discriminant dressing

There is an explicit normalized target for the secondary
operations of the finite-rank physical algebra. On the regular
scalar locus it is simply the free diagonal theory. The
comparison on forms is polynomial even before localization.

Use the perturbative relative cohomology ring $\mathcal H$,
generators and loop coefficients of
[the sharp dressing theorem](sharp-jet.md). Let $\mathcal D$
be the permutation-invariant algebra of jets of $N$ odd
**scalar** superfields $C_i$, with the same tangent and odd
coordinates and the constant ghost removed. In the traceless
theory impose $\sum_i C_i=0$. It has zero differential and
ordinary multiplication. Its rooted secondary bracket is the
single free contraction with color matrix
$$
      \tau P_{ij},\qquad \tau=\tfrac12,\qquad
      P_{ij}=
        \begin{cases}
          \delta_{ij}&U(N),\\
          \delta_{ij}-1/N&SU(N).
        \end{cases}
$$
As in the interacting theory, tangent derivatives on the first
input use the integrated vertex, those on the second the root.
We retain an arbitrary tangent momentum $\lambda$ on the
integrated insertion. Setting it to zero gives the usual
rooted operation.

There is a unique marked-ring homomorphism
$$
                \mathcal R:\mathcal H\longrightarrow\mathcal D
                                                               \tag{1}
$$
taking every single graviton to its ordinary diagonal formula.
It preserves translations and the entire polynomial family of
secondary brackets, for **both inputs arbitrary**.
After inverting the discriminant of any one nonzero scalar
direction it is an isomorphism of the localized algebras.
For each weight $W=E-R_1$, the kernel in this weight is killed
by marked multiplication with $\Delta^{\max(0,W-1)}$.
The kernel is an ideal for both operations. No quotient by
total tangent derivatives is needed.

[The finite-coupling Cartan construction](https://arxiv.org/pdf/2612.11948#page=18)
also identifies the scalar polarizations and their descendants,
using protected superconformal transformations. Here we use
the explicit perturbative graphs, including the exchange
primitive and the marked homotopy. The comparison includes
all momenta and the full second argument, without postulating
a finite-coupling contour action. This identifies what the
punctured-bulk comparison must reproduce on the regular part
if it identifies the graviton generators and these operations.
It does not give an unmarked punctured-bulk amplitude.

## Coincident directions

Use formal even tangent coordinates $x$ and odd coordinates
$\rho$, and left odd derivatives. Consider a constant odd
direction
$$
                 U=a\cdot\partial_\rho+h\cdot\partial_x ,
$$
with three even parameters $a$ and two odd parameters $h$.
Then $U^2=0$ and $UC$ is even. With another such direction
$V$ at the **same** coordinates, the following facts are
valid coefficientwise on relative cohomology.

* In products of traces of words in $UC,VC$ the marked product
  is ordinary. Each word is a cycle.
* Within traces we may commute the two matrices in cohomology.

Indeed the classical variation of either matrix is the gauge
commutator with $C$. Every contraction from such a letter
to an interaction contains a common linear factor of the
odd coordinate difference, chosen to annihilate both normal
directions. Deleting the inputs leaves a forest by the odd
deltas. In a marked graph each interaction component touches
both inputs by the [product forest theorem](../../../../sources/LLC_main.tex#L3581).
Two spokes into that component bring the same odd factor,
so all positive terms vanish. For a single word, all spokes
of a positive fan have the same odd argument and at least
two spokes occur. For the exchange primitive the exceptional
letter $VU C$ still has the common factor in its contraction,
and its classical variation is
$$
       Q_0(VU C)= C(VU C)+(VU C)C+(UC)(VC)-(VC)(UC).
$$
All other gauge terms cancel inside the trace. This is the
[exchange argument](../../../../notes/reviews/2026-12-13-tilted-gravitons.md#exchange-primitive-at-tangent-jets)
and works with spectator traces by the same common factor.
One can choose the annihilator first for ordinary independent
normal vectors and extend all identities by polynomiality
in the parameters. Common tangent displacement and all
coefficient extractions preserve the identities.

## Spectral traces give actual scalar superfields

Invert $\Delta$ for $A=\gamma^1$ and adjoin ordered eigenvalues
of $A$ by the splitting extension of its characteristic
polynomial. This is faithfully flat, as seen by adjoining one
root at a time by monic equations and removing the corresponding
factor. Set
$$
        M=\partial_{\rho_1}C(x,\rho),\qquad Z=U C(x,\rho).
$$
The power sums of $M$ determine its formal eigenvalues
$\mu_i(x,\rho)$ uniquely with the chosen constant values,
since the power matrix is invertible there. Write
$E_i(M)=\prod_{j\ne i}(M-\mu_j\,1)/(\mu_i-\mu_j)$ and set
$$
                       L_{U,i}=\operatorname{Tr}(E_i(M) Z).
$$
Traces with spectral coefficients mean finite linear combinations
of trace words with coefficients in this extension, expanded
in $x,\rho$ as necessary. Products at common arguments use
the preceding calculation. The spectral coefficients themselves
come from power sums of $M$ by ordinary operations on
commuting cycles, which agree with their marked products.
For identities with denominators one may equally clear the
discriminant of $M$ before taking classes.

For every $p\ge1$ we have in this ring
$$
                   \operatorname{Tr}(Z^p)=\sum_i L_{U,i}^p .   \tag{2}
$$
This needs only one pair $M,Z$. Insert $\sum_i E_i(M)=1$
in the trace, commute $M$ through $Z$ by the exchange rule,
and use $E_i^2=E_i$ to insert $E_i$ between every pair
of factors in the $i$th summand. Rank one gives the displayed
power. To see the last identity before taking classes one
can use generic even matrices with distinct eigenvalues,
clear denominators and extend the polynomial identity to the
even supercommutative coefficients. All exchanges use only
the two directions under consideration. In particular there
is no need for three noncommuting matrices to have simultaneous
spectral representatives.

One explicit telescoping formula for the exchange, with
$E=E_i(M)$ and $z=\operatorname{Tr}(E Z)$, is
$$
 \operatorname{Tr}(E Z^p)-z^p
   =\sum_{m=1}^{p-1} z^{p-1-m}
                 \operatorname{Tr}(E[E,Z] Z^m).
$$
This follows from $EZE=zE$. In each summand expand
$[M^k,Z]=\sum_{j=0}^{k-1}M^j[M,Z]M^{k-1-j}$ to use the
single exchange primitive above.

Now $L_{U,i}$ is linear in the direction parameters. Apply
$U$ to (2) in the **formal coordinates**. This differentiates
the full identity including the varying spectral coefficients.
Since $U^2=0$, the left side is killed and
$$
                  \sum_i L_{U,i}^{p-1} U L_{U,i}=0
                                  \qquad (1\le p\le N).
$$
At $U=\partial_{\rho_1}$ the coefficient matrix has invertible
determinant. Hence $U L_{U,i}=0$ by expansion about that
direction and polynomiality. In the traceless theory the
$p=1$ identity just uses $\sum_i L_{U,i}=0$.

This closure determines a potential $C_i$ with $U C_i=L_{U,i}$
for every $U$. Explicitly on the direction parameters introduce
the odd derivative
$$
           K=\rho\cdot\partial_a+x\cdot\partial_h .
$$
The anticommutator $UK+KU$ counts total degree in $x,\rho,a,h$
by its value on those generators. Thus apply $K$ to each
homogeneous piece of $L_{U,i}$ and divide by its positive
total degree. The resulting odd field has no undifferentiated
constant and is unique with this convention.

The map sending diagonal jets to the corresponding coefficients
of these potentials is inverse to the localized triangular
identification. Indeed by polarizing (2) it sends the
diagonal formulas for all selected generators to their
actual classes. Over the splitting extension the
[inverse power matrices](regular-jet.md#changing-coordinates-with-and-without-shifts)
recover **all** individual jets from those generators.
Thus no relations or choices remain. The construction is
equivariant in the ordered roots, and inverting their
discriminant gives the localized isomorphism on permutation
invariants. Equation (2) proves the ordinary Cartan formula
for every graviton, including every mixed tangent coefficient.
Tangent and odd translations are compatible on these formulas.
For the odd translations use the
[common translation of the interaction kernels](translations.md#odd-translations)
also for a marked graph. Removing the undifferentiated constant
amounts to taking potentials modulo constants.

## Why no denominator remains on a quantum class

For each scalar direction use a determinant-one change of the
normal coordinates. This preserves both the odd integrations
and the edge deltas. On the overlap of any two discriminant
charts the resulting maps agree. Both take all graviton
formulas to the ordinary diagonal expressions, and graviton
products generate the localization on the first chart.
In particular the image of every class has an expression
with denominator a power of the first scalar discriminant
and another with denominator a power of the second.
In the labeled diagonal polynomial algebra these discriminants
depend on disjoint even variables and are coprime, including
after imposing trace zero. Resolve in exterior monomials and
use unique factorization on each coefficient. The common value
is polynomial, proving existence of (1). Uniqueness follows
after localization, since the target discriminant is a
non-zero-divisor. If a class maps to zero, its dressed
polynomial in the selected generators also maps to zero,
so it vanishes by algebraic independence. The bound on its
kernel follows from (1) of the [sharp calculation](sharp-jet.md).

## The support on the scalar locus

In excess zero, i.e. one derivative per letter counting odd
and tangent derivatives together, $\mathcal R$ is an
isomorphism onto the full ring of permutation invariants
in three even and two odd coordinates per color (with the
trace constraint when imposed). This follows from the
[previous cohomology calculation](../perpendicular/ghost_period.md#the-relative-row-with-one-derivative-per-letter).
Indeed every diagonal power sum in these five letters lifts
by (2) at $x=\rho=0$, expanding in $a,h$. Its lift is the
graded symmetrization of the corresponding trace.
Products in this row are ordinary even for several different
directions, because both spokes into one collapsed interaction
component leave at least two factors of the same odd
difference each, exceeding its three variables. Thus
the map agrees on lifts with the
[Wick functional](../../../../notes/reviews/2026-12-13-ghost-period.md#wick-graph-on-the-colors)
and the lifts span. To pass from full to traceless matrices,
split off the free center. Every fan with a central contracted
letter vanishes, as does a central interaction endpoint, so
cohomology splits with the free central jets. On the diagonal
side these jets are the means of the coordinates. Setting
the means to zero gives the traceless statement. In this row
the ordinary product splitting agrees with the marked one.

In particular the subalgebra generated by polarized scalar
traces is the actual polynomial algebra of invariants of
unordered scalar triples, with the trace condition as needed.
Its power sums generate by expanding products and inducting
on the number of distinct color labels.
The kernel of (1) as a module over that scalar algebra is
supported where **at least two entire scalar triples agree**.
Indeed finitely many distinct triples are separated by a
linear form avoiding finitely many proper hyperplanes.
The corresponding scalar discriminant is invertible near
that point. This containment does not assert nonzero
torsion at every collision.

## Momentum and the marked Jacobi identity

For homogeneous inputs $F,G$ write $\{F_\lambda G\}$ for
the interaction-dressed secondary bracket with the first
insertion multiplied by a plane wave. Here the two commuting
entries of $\lambda$ are dual to **ordinary coordinate**
derivatives in the [root convention](../../../../sources/LLC_main.tex#L1868).
Equivalently the injected momentum at that insertion is its
surviving-letter derivative plus $\lambda$. This is a
polynomial at each fixed input, by the chord formula and
the finite derivative and odd counts.

One can implement the plane wave by adjoining an even free
letter $e$ with decoupled partner never used, then evaluating
$\partial^\alpha e$ at $\lambda^\alpha$ at the end. No
physical interaction contracts this letter. In particular
$\mathbf Q(eF)=e\mathbf QF$ because in a one-input operation
the insertion is the root. Thus the
[dressed differential identity](../../../../sources/LLC_main.tex#L2842)
gives an operation on cohomology. The relative condition
is preserved also by the homotopies below. An interaction
with a survivor has degree two and a vanishing injection
would give a redundant resistance, as in the
[relative graph argument](regular-jet.md#the-grading-and-the-distinguished-generators).

The identities we use in cohomology are
$$
 \begin{aligned}
 \{F_\lambda (G\star H)\}
    &=\{F_\lambda G\}\star H+
      (-1)^{(|F|+1)|G|}G\star\{F_\lambda H\},\\
 \{F_\lambda G\}
    &=-(-1)^{(|F|+1)(|G|+1)}
          \{G_{-\lambda-\partial}F\}.
 \end{aligned}                                                 \tag{3}
$$
In the last formula differentiate the **whole output**
in each polynomial coefficient.

For the first identity use the
[dressed Jacobi homotopy](../../../../sources/LLC_main.tex#L2944)
on $eF,Ga,bH$ with one free auxiliary pair $a,b$ of
parities zero and one. Keep the unique contraction of
that pair. In the inner brackets with $eF$ the spectator
$a$ or $b$ is at the root and is never differentiated.
Passing $b$ through the odd bracket contributes the extra
$(-1)^{|F|+1}$, yielding the displayed sign. In an outer
marked operation, jets of $e$ that survived the inner
bracket could receive further derivatives. Before evaluating
them, use associativity in the free extension. Multiplication
by each jet of $e$ is strictly ordinary, since a positive
marked graph requires a physical spoke at that insertion.
Thus such jets factor out of either marked argument on
cohomology. Evaluation commutes with the physical
differential. This proves the first identity at every
momentum, including the outer derivative terms.

For the second identity interchange the root with the
integrated insertion. In a graph let the momenta of surviving
letters at all vertices be independent formal variables.
Conservation fixes the root injection as the negative
sum of the others. After the interchange the new external
parameter must therefore be minus the old parameter minus
the sum of **all** surviving momenta, giving the shift in (3).
There is no parity from changing the origin in complex
dimension two. The input permutation and the
[bracket prefactor](../../../../sources/LLC_main.tex#L1799)
give $(-1)^{|F||G|+|F|+|G|}$. This proves the formula
on the full graph kernels. In particular one cannot infer
unshifted antisymmetry by setting $\lambda=0$ alone.

## The normalized two-input calculation

Use two directions $U=a\cdot\partial_\theta+h\cdot\partial_x$
and $V=b\cdot\partial_\theta+k\cdot\partial_x$ as above,
with independent parameters. Let the first and second
fields be taken at $(x,\rho)$ and $(y,\sigma)$ respectively.
Put $d=\rho-\sigma$, $D=d_1d_2d_3$, $H_a=a\cdot\partial_d D$,
$H_b=b\cdot\partial_d D$, $\omega=\det(d,a,b)$,
$\eta=h\cdot\lambda$ and $\zeta=k\cdot\lambda$.
All odd factors below are written in their order of
multiplication. Define at a **common** argument
$$
 S_{p,q}=
 \sum_{i,j}P_{ij}(U C_i)^{p-1}(V C_j)^{q-1}.
$$
Then for all $p,q\ge1$ the exact polynomial answer is
$$
\begin{aligned}
 &\mathcal R\Big\{
      \operatorname{Tr}((UC)(x,\rho)^p)_\lambda
      \operatorname{Tr}((VC)(y,\sigma)^q)\Big\}\\
 &\quad=\tau p q\,e^{(y-x)\cdot\lambda}
  \left[
    \big(\omega+\eta H_b-\zeta H_a+D\zeta\eta
                          -(H_a+D\eta)V\big)\,S_{p,q}
  \right]_{(y,\sigma)} .
\end{aligned}                                                   \tag{4}
$$
Here polynomiality refers to each input coefficient.
$V$ differentiates the common argument before substitution.
In particular the factors $d$ and the plane wave are
external to this differentiation.

The [odd difference argument](protected.md#absolute-secondary-bracket)
kills positive loops between these two single gravitons
regardless of injected momentum. The remaining edge is
the [rooted jet contraction](../../../../notes/reviews/2026-12-13-tilted-gravitons.md#root-displacement-and-contact-signs)
with the first momentum shifted. In detail let $L$
differentiate only the surviving first block. Translating
that block to $y$ leaves $e^{(y-x)\cdot\lambda}$.
The two contracted derivatives supply
$$
      (a\cdot\partial_d-h\cdot(L+\lambda))
      (-b\cdot\partial_d+k\cdot(L+\lambda))D.
$$
This uses the normalization $-\partial_{d_1}\partial_{d_2}D=d_3$.
The coefficient of the common uncontracted blocks in
color is $\tau p q$ multiplying the joined trace, and in
the traceless theory subtract $1/N$ times the two separate
traces by completeness.

To verify all signs, let $R(d)=(UC)(y,\sigma+d)^{p-1}$,
so $(a\cdot\partial_d+h\cdot L)R=0$. The constant-momentum
part reduces to $(\omega-H_a V)R(0)$ by the
[zero-momentum identity](../../../../notes/reviews/2026-12-13-tilted-gravitons.md#root-displacement-and-contact-signs).
The additional polynomial acting on $R(d)$ is
$$
    \eta H_b-\zeta H_a+
                D(\zeta\,h\cdot L+(k\cdot L)\eta+\zeta\eta).
$$
Use $H_b R(d)=H_b R(0)+D(b\cdot\partial_d R)(0)$ and
likewise for $a$. The $+D\zeta(a\cdot\partial_d R)(0)$
term cancels $D\zeta\,h\cdot L R(0)$.
The two remaining derivatives give $-D\eta V R(0)$.
Since $V(VC)=0$, the $V$ derivative can act on the
entire common product. The exchange primitive and
coincident-product rule replace the joined trace by its
polarized average and the two separate traces by their
marked product. Applying (2) gives $S_{p,q}$.
This proves (4). The same single-edge calculation on
diagonal scalar fields gives exactly its right hand side,
with the matrix $P$ in the free contraction.

## Passing from two generators to all classes

Fix the first input to be a single graviton. The difference
between the image of the interacting bracket and the
free bracket of the images is a derivation in the second
input along $\mathcal R$ by (3). It vanishes on the
generators, hence on $\Delta$ and all graviton products.
For an arbitrary second class multiply by a sufficiently
high power of $\Delta$ using the dressing theorem.
The derivation rule gives the same power times the
difference. That power acts injectively on the polynomial
target, so the difference vanishes. The shifted skew
identity and translation compatibility give the result
with the **second** input a single graviton. Repeat the
derivation argument with arbitrary first input. Thus
$$
              \mathcal R\{F_\lambda G\}
                     =\{\mathcal R(F)_\lambda\mathcal R(G)\}_{\rm free}
                                                               \tag{5}
$$
for all classes. The same rules determine the localized
operations uniquely since a derivation on an inverse follows
from its value on the element, and skew then fixes inverses
in the first argument. This proves the ideal and localized
comparison assertions. In particular every obstruction to
(5) at the level of representatives must disappear in the
polynomial Cartan image. The kernel and the unmarked
interacting bulk comparison still require independent tests.



## Exact checks

The [replay](regular-action.py) checks 1,056 rank-one
exchange identities and 568 metric entries in the full and
traceless theories, ranks two through nine. It checks the
potential anticommutator on 1,800 monomials.
For (4) all normal directions, both injected momenta,
the Fourier parameter and the seven odd labels are
symbolic. The 44-term raw edge agrees with its reversed
edge, and the reduction gives the same 200 surviving terms
over the eight exterior primitives. These suffice because
on the chart $a_1\ne0$ multiplication by $d_1/a_1$
anticommutes with $a\cdot\partial_d+h\cdot L$ to the identity.

~~~sh
python3 -B regular-action.py | cmp - regular-action.json
~~~
