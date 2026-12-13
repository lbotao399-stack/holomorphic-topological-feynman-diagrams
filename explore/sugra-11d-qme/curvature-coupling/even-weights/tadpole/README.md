# Formal solution of the flat local collision equation with a linear density

Work in the flat, translation-invariant, $SL_5$-invariant, holomorphic
full-wedge potential theory. Allow even local changes with unrestricted
ordinary degrees and determinant characters, including a linear density.
Use polynomial jets in each fixed field arity and formal power series
in field arity and in the loop and cubic parameters. At first set the
cubic coupling $g=1$.

**Theorem in this enlarged problem.** The classical action admits a
formal solution of the local graph master equation with nonzero
one-loop density coefficient. In particular the self-bracket of the
degree-twelve partner can be offset at degree 22 by a new one-loop
term of degree 24, up to a local tree boundary. The construction
continues recursively. It does not assert that the isolated
self-bracket vanishes or is a boundary. The solution changes the
flat scalar-ghost equation and does not preserve the
[physical grading](../physical.md). The [finite-scale comparison](finite.md)
gives a formal effective master equation at each positive heat scale. There is no claim of
an untwisted quantum supergravity or a quantum theory at the original
vacuum.

## Two formal parameters

Let $I$ be the holomorphic tree interaction including the holomorphic
linear differential as its quadratic term. Write $Q=\{I,-\}$ for
the tree differential, also denoting the corresponding differential
on absolute jets by $Q$. Choose the sign of the volume $V$ so
$b=\{V,-\}$ sends $\beta(0)$ to one and kills the other jet generators.
Thus $V=\int\nu$ up to sign. The [graph operation](angular.md)
on an even interaction $J$ is
$$
 \mathcal F_u(J)=\frac12\{J,J\}+\sum_{r\ge1}u^r\mathcal O_{2r}(J).
$$
Here $\mathcal O_{2r}$ is the connected $2r$-loop contact with
$10r+2$ vertices and $12r+1$ internal edges, with all Wick placements.
We use its three properties
$$
 \mathcal F'_u(J)\mathcal F_u(J)=0,\qquad
 \mathcal O_{2r}(J+\tau V)=\mathcal O_{2r}(J),\qquad
 \mathcal F_0(I+\tau V)=0.
$$
The parameters $u,\tau$ are even and independent until specialization.

Seek a series
$$
 J=I+\tau V+\sum_{n\ge1}u^n \tau^{1-2n} P_n(\tau)
$$
with $P_n$ regular at $\tau=0$. Put $D$ for ordinary degree, $w$
for potential count, $k$ for determinant exponent and $W=10k-5w$
for principal weight. For each term in $P_n$ of $\tau$-power $j$
the required degrees are
$$
 D=12n-3j,\qquad W=20n+5j.
$$
In particular these are polynomials in $\tau$ since $D\ge0$. Write
$J_{<n}$ for the partial sum before term $n$. The equation to be
solved is
$$
 (Q+\tau b)P_n=-\tau R_n,\qquad
 R_n=\tau^{2n-2}[u^n]\mathcal F_u(J_{<n}).
$$
The right hand side is regular. Indeed a tree bracket of two earlier
corrections has minimum $\tau$-power $2-2n$ before the shift.
A $2r$-loop term using $a$ earlier corrections and no volume has
minimum power $a-2(n-r)$, giving $a+2r-2$ after the shift. Hence
$$
 R_1(0)=\mathcal O_2(I),\qquad
 R_n(0)=\tfrac12\sum_{i=1}^{n-1}\{P_i(0),P_{n-i}(0)\}
 \quad(n>1).
$$
Induction and the first graph identity give
$(Q+\tau b)R_n=0$ since all lower $u$ coefficients of the defect
are zero. Notice that this uses higher contacts even to control
the self-bracket at the second step.

For a coefficient $u^n\tau^a$ of $J$ the degrees are
$D=3+6n-3a$, $W=-5+30n+5a$. A contact of $2r$ loops removes two
ordinary degrees and one potential per edge. It supplies $10r$
new derivatives of external fields in addition to the holomorphic
derivatives on its vertices, counting a derivative on a contracted
letter as transferred to the output. Thus the determinant exponent
is the sum of input exponents plus $2r$. The same rule holds
for the tree bracket at $r=0$. Substitution gives the degrees
of the $j$th coefficient of $R_n$ as
$$
 D=12n-2-3j,\qquad W=20n+5+5j.
$$
They agree with the linearized equation since $Q$ has shifts
$(1,0)$ and $b$ has shifts $(-2,5)$.

## A lifting calculation for the linearized equation

Use the [five-translation resolution](../volume.md#passage-between-integrated-and-absolute-cochains)
before setting the density to one. Let $h_i$ be the odd insertion
sending $X^a(0)$ to $-\delta_i^a$, $\beta(0)$ to $\gamma_i(0)$,
and all other letters to zero. It commutes with total derivatives.
Its graded commutator with $Q+\tau b$ is the total derivative
$D_i$. These identities also hold before the strict quotient by
the [full component calculation](../../../collaboration/current_complex/README.md#smooth-representatives-of-one-loop-counterterms-at-the-source-weights).
Each exterior generator has degrees $(-1,2)$ in $(D,W)$, and
$\tau$ has degrees $(3,-5)$. Thus the same Cartan conjugation
works over power series in $\tau$ and preserves both gradings.
At every positive polarized arity the unrestricted coefficient
module is free in total momentum before taking permutation symmetries.
Constants in the resolution have $W\le10$, too small in the
calculations of $R_n$ and its primitives. The resolution is therefore
valid throughout, also at $\tau=0$. The resulting absolute classes
come with exterior generators. Reinstating the integrated local
class in exterior degree zero means taking the density modulo total
derivatives. In exterior degree five it means doing all five
insertions in order with the fixed orientation sign.

Let $\mathcal A$ be the **full absolute** subalgebra on $X,\nu,F$
and all their jets, with $F=\partial\gamma$ closed and $X$
unconstrained. The central model for the absolute calculation is
$$
 \mathcal A[[\tau]][\beta_0],\qquad
 d|_{\mathcal A}=Q,\quad d\tau=0,\quad d\beta_0=\kappa+\tau,
 \qquad
 \kappa=\tfrac12 F_{0,ab}X_0^a X_0^b .
$$
Here $\beta_0=\beta(0)$ is odd with square zero. Its inclusion
into unrestricted absolute potential jets is a quasi-isomorphism.
At $\tau=0$ filter by field arity. At the linear differential the
symmetric potential derivatives pair with the positive scalar
derivatives, leaving exactly the closed two-form jets and the
undifferentiated scalar. The density-divergence differential is
the same on both sides. The remaining terms increase arity.
Then filter by $\tau$, or solve successively in its powers.
In the fixed grading range the latter filtration is finite.

The map to $\mathcal A$ setting $\beta_0=0,\ \tau=-\kappa$
is a quasi-isomorphism. Indeed translation of the even variable
by $\kappa$ is defined since $\kappa^3=0$, and the resulting pair
is contractible. Evaluation preserves both gradings. Consequently
each absolute class of $R_n$ can be represented by a single
$\tau$-independent field-strength cocycle. The linear
$\mathfrak{sl}_5$ acts trivially on its cohomology by Cartan
insertion, so only exterior degrees zero and five survive on
invariants. The same conclusion at $\tau=0$ follows on the
central model since linear fields contract $\kappa$ to zero.
All comparisons commute with reduction modulo $\tau$ in the
following sense. A chosen representative in $\mathcal A$ gives
the same potential class as the corresponding absolute term of
$R_n(0)$ after setting $\tau=0$.

For each of the two exterior degrees let $A$ denote this representative.
We need its class to vanish upon restriction to
$$
 \mathcal B_{\rm full}=\mathcal A/(X_0,v),\qquad
 v=*(F_0\wedge F_0)/2 .
$$
Two facts about this restriction will be used.

* Its map to the strict cone complex of [the central product proof](../cone.md)
  is a quasi-isomorphism. At the field-arity filtration the linear
  pairs are precisely the density jets with the corresponding
  divergence jets. Their independence is unaffected by omitting
  $X_0$ and imposing the homogeneous relations on $F_0$. The
  nonlinear terms preserve the ideal and increase arity.
* At $\tau=0$, the inclusion of $\mathcal B_{\rm full}$ in the
  absolute potential quotient by $(X_0,v,\beta_0)$ is also a
  quasi-isomorphism. This is a differential ideal since
  $Q X_0=v/\rho(0)$ modulo $X_0$, $QF_0$ modulo $X_0$ is a linear
  change of frame, and $Q\beta_0=\kappa$. The same symmetric
  potential pairs as above remain free of the Pfaffian relations.

If the class of $A$ restricts to zero, choose $A$ with at least
one $X_0$ in each term. Indeed subtract $Q$ of a lift of a primitive
and remove the remaining zero-translation terms $\sum_i v^i B_i$
by subtracting $Q(\rho(0)\sum_i X_0^i B_i)$. The
[translation lemma](../cone.md#eliminate-translations) gives
a cochain $C$ such that
$$
 Q C=-\kappa A,\qquad
 C\in (X_0)^4 .
$$
The translation-lowering differential is just the Koszul
differential there multiplied by the unit $1/\rho(0)$.
The primitive starts at four translations because the product
starts at three, and every later step increases that count.
All operations on density coefficients can be done in the
field-degree completion, with at most five translation steps.
In particular
$$
 d(C+\beta_0 A)=\tau A .
$$
Undoing the Cartan conjugation now gives $P_n$ solving the
linearized equation. More explicitly, write $R_n$ as the integrated
images of the two $A$'s plus a $(Q+\tau b)$-boundary. Use the
negatives of the corresponding chain-map images of $C+\beta_0 A$.
In the raw ordered-insertion convention each block of $p$ insertions
requires the extra sign $(-1)^p$, since $d$ anticommutes with each
insertion modulo total derivatives. Subtract $\tau$ times the primitive of that boundary. Hence
$P_n(0)$ is **exactly** a sum of terms of these two types
$$
 \int (C+\beta_0 A),\qquad
 \int h_1\cdots h_5(C+\beta_0 A),
 \qquad A\in(X_0),\quad C\in(X_0)^4,
$$
absorbing orientation signs into the choices.

### Explicit translation primitive

The calculation of $C$ also has a two-step polynomial formula.
Write $\Theta=X_0^1\cdots X_0^5$ and $\partial_i^0$ for left
differentiation in $X_0^i$. The component $A_1$ with one
translation obeys $\sum_i v^i\partial_i^0 A_1=0$ by $QA=0$.
The [Pfaffian resolution](../cone.md#puncture-the-cone) implies
$$
 A_1=\sum_i(\partial_i^0\kappa)a_i
$$
with translation-free coefficients $a_i$. Indeed the rows of
the skew matrix $F_0$ generate all relations among the $v^i$.
This is coefficientwise in the other independent jets.
For $\delta=\sum_i v^i\partial_i^0$ the exterior identity
$\delta\Theta=\kappa^2/2$ gives
$\delta(\partial_i^0\Theta)=-\kappa\partial_i^0\kappa$.
Set
$$
 C_4=\rho(0)\sum_i(\partial_i^0\Theta)a_i .
$$
Then $-\kappa A-QC_4$ begins in translation count four and is
closed. Write its count-four part as $\sum_i(\partial_i^0\Theta)a_i'$.
Closure gives $v^i a_j'=v^j a_i'$. Thus $a_i'=v^i B$ with polynomial
$B$, since the five Pfaffians have no common irreducible factor.
This last argument can also be applied coefficientwise in the
other jets. Then
$$
 C=C_4+\rho(0)\Theta B
$$
solves the full equation. The residual has translation count five
and is killed by $\delta$, hence is zero. This formula uses no
division by a field or its momentum in the resulting polynomials.

## Why every required restriction vanishes

For $n=1$, exterior degree five gives ordinary degree fifteen and
weight fifteen. The [cone vanishing](../cone.md) and the first
comparison above give the assertion. Exterior degree zero gives
ordinary degree ten and weight 25. Its absolute potential class
is zero by the [all-count marked-slot proof](../cone.md#consequences-for-the-entire-degree-ten-graph-class).
By the second comparison its restriction is zero too.

For $n>1$ it is enough to check the displayed brackets in $R_n(0)$.
For an integrated local functional $L$, write $\delta_L$ for its
Hamiltonian vector field on absolute jets. This is an evolutionary
derivation, acting on derivatives by differentiating its action on
the original letter. If $QL=0$ modulo total derivatives then
$[Q,\delta_L]=0$ on absolute jets by the variational Jacobi
identity, since total derivatives have zero variational derivative.
In particular this holds for both types just constructed separately.

The insertions $h_i$ are Hamiltonian as well. In the canonical
convention $\{\mu^a,\gamma_j\}=-\delta^a_j$ and
$\{\nu,\beta\}=1$, the Hamiltonian $-\int\rho\gamma_i$ sends
$\mu^a$ to $-\rho\delta_i^a$ and $\beta$ to $\gamma_i$.
The same statement holds with all Hamiltonian signs reversed
in the opposite bracket convention. A five-insertion functional
$L$ is killed by every $h_i$ since the insertions anticommute.
Thus $[h_i,\delta_L]=0$ for this type of $L$.

For a bracket with at least one exterior-degree-zero factor, apply
the Hamiltonian vector field of the other factor to that zero-degree
density. For a bracket of two five-insertion factors, commute the
Hamiltonian vector field past all five insertions. In either case
the result is the appropriate integrated image, up to sign, of
the closed absolute potential cochain
$$
 \delta_L(C+\beta_0 A).
$$
Its class restricts to zero in the potential quotient by
$(X_0,v,\beta_0)$. In fact $\delta_L C$ has at least three
untouched translations. The term $(\delta_L\beta_0)A$ retains
at least one, and the last term contains $\beta_0$. This argument
does not require $\delta_L$ to preserve the quotient. The second
comparison proves exactly the required restriction of the
field-strength representative. This closes the induction.

## Recovering both couplings

In a term $u^n\tau^a$ of $J$ with $w$ potential slots attach the
factor
$$
 g^{(w-1+2n+a)/2}.
$$
For $I$ this includes precisely the classical cubic coefficient,
and for $\tau V$ it is one. The parity of the exponent numerator
follows either by the count filtration or from
$W=10k-5w=-5+30n+5a$. Since $a\ge1-2n$ for every correction,
all powers are nonnegative. On a $2r$-loop contact the sum of
input exponents is the exponent for the output by
$w_{\rm out}=\sum w_i-(12r+1)$ and $n_{\rm out}=r+\sum n_i$.
Hence the equation survives this replacement including at $g=0$.

Finally set $u=\hbar^2$ and $\tau=c\hbar$ for any nonzero constant
$c$. Every correction has loop order $\ell=2n+a\ge1$. At fixed
$\ell$ its ordinary degree is $3+12n-3\ell$. Each field contributes
at most two, so at any fixed field arity only finitely many $n$
contribute. A fixed graph contact uses finitely many vertices and
contractions, so specialization commutes with the equation. In
particular the one-loop action has the volume and successive
terms in degrees $12,24,36,\ldots$. The degree-ten mixed bracket
removes the original two-loop graph class. The degree-22 term,
and then each following degree, is treated by the same recursion.


## Checks

[Exact replay](check.py) · [Receipt](result.json)

The polynomial test keeps the ten $F_0$ coordinates independent.
It checks the five relations and primitives above in the leading
Koszul complex with the additional scalar generator, and divides
$\tau^j-(-\kappa)^j$ by $\tau+\kappa$ through $j=39$.
For the one-edge tree, differentiating the radial power $m$
times supplies $(-1)^m$ times the rising product beginning at
$11/2$. Independent real-coordinate Gaussian moments cancel
this product on the unit sphere, leaving $(-1)^m\alpha!$
on the matching holomorphic monomial of multi-index $\alpha$.
Nonmatching multi-indices vanish by the five separate circle
rotations. The script checks 6,188 matching cases through degree
twelve, the two degree counts in each contact and the orientation
parities and labelled weights of 560 splits through $n=32$.
These are finite controls for the general arguments.

~~~sh
python -B check.py | cmp - result.json
~~~
