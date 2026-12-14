# Double poles and the final three-ghost row

I checked the [two-charge bound](../../explore/physics/3d-induced-level/pure_bound.md)
with the grading, zero flavour and zero-level assumptions of that
note. I use the [all-spin cancellation](2026-12-13-pure-ghost.md)
and the cited spin-six and spin-seven ranks. My check here is of the
passage to all spins, including the localization and its compatibility
with the two-loop operator.

## Localization and comparison

The horizontal complex on the two scalar constants is exact except
for the double-pole quotient. This can be checked one Laurent
monomial at a time, and taking zero flavour preserves the splitting.
In each nontrivial localization the first differential for the
positive ghost filtration replaces the $B$ jets by the corresponding
odd jets from the charge sum. Its triangular coefficient on the
selected species is invertible. Replacing those new odd variables
back by the $B$ jets gives a contracting homotopy after dividing by
the number of involved letters. It preserves the spin and flavour
conditions. The remaining partners alone must account for $a$, so
the localized classical cohomology begins at $R=a$.

Thus the kernel of the total complex's map onto the original
column has no cohomology below total degree $a+1$. The comparison
from the double poles to the global row is an isomorphism below
$a$, and injective at $a$. In particular for an input of count
five the target has count three and degree three. Only injectivity
is needed at that endpoint.

For compatibility I checked that the two-loop operator first extends
on the full absolute algebra. In a fixed finite set of jet variables
the allowed contractions give a finite sum of normal-ordered
differential operators of order at most three. The same locality
holds for compositions appearing in the anticommutator with the
classical operator and the commutator with translation. To see why
the identities survive localization, recover each coefficient of
a normal-ordered operator inductively by applying it to the
corresponding monomial after removing all lower orders. Odd
variables enter at most once each, and the remaining diagonal
factor is a nonzero signed product of factorials. Thus a zero
operator on the polynomial algebra is still zero on fractions.
At zero flavour the constant ghost action cancels. Every emitted
ghost has positive order, and an abelian ghost is never contracted.
The comparison therefore applies on the relative complex. The
vertical sign of the odd map is positive in both columns zero and two.

## The kernel and its two-loop detection

With the pole and momentum symbols of the proof, differentiation
in the pole variable sends $x^j/j!$ to $x^{j-1}/(j-1)!$, hence
implements multiplication by the scalar constant even at a simple
pole. The difference of two slot equations is the difference of
the two slot derivatives times an operator with constant term
$\phi_{i,1}$ and higher derivatives. On bounded polynomial degree
this operator becomes invertible upon adjoining $\phi_{i,1}^{-1}$.
The original polynomial equations have no torsion in this variable.
Consequently the slot dependence reduces to their sum $Z$.

At the top $Z$ power both poles are simple. The map
$\phi_{i,r}\mapsto r t_i^{r-1}$ on each of the two remaining
positive scalar jets gives the gauge shift by
$r\binom{r-1}{n}=(r-n)\binom rn$. Terms where $r=n$ lose a pole
and vanish. The first two ghost equations therefore restrict the
coefficient to an affine polynomial of $v t_1-u t_2$ if $u+v\ne0$.
At opposite charges all powers of $t_1+t_2$ are killed by every
higher shift as well. The displayed double-pole generators are
closed. The top term of one translation multiplies by $Z$ and
the other terms have smaller $Z$ degree, proving both the span
and the independence in (1).

The only ghost-free two-loop contribution on an undifferentiated
double-pole generator comes from the fan contracting three $B$
slots. Its odd permutation $(2,1,4,3,5,0)$ has seven inversions.
The ordered assignments give $a(a-1)(a-2)$, the current moment
gives $1/3$ and the charge factor is $q_i^3$. These yield (7)
with the displayed minus sign. At the target the distinguished
partner may occupy any of the $a-2$ slots. If the output were
classically exact, subtracting the equations for slots $j,k$
would cancel the pole derivative. Taking the highest degree after
this subtraction forces the same difference of slot derivatives
of one primitive to have leading terms
$$
 \frac{a(a-1)}3 u^2 W_m (z_j-z_k) Z^d,\qquad
 \frac{a(a-1)}3 v^2 W_m (z_j-z_k) Z^d .
$$
The highest translation exponent in any nonzero combination is
unique at fixed spin, so these terms cannot agree at unequal
charge squares. The comparison above proves injectivity on the
original classes for every $a\ge5$.

## Scope of the final series

At count four the target does not satisfy that injectivity
hypothesis. Instead the lower-spin rank test and the commutator
of jet lowering with translation suffice. The lowering operator
annihilates $c_1$ and so preserves the relative space. If translation
kills a positive-spin classical class, the smallest vanishing
lowering power $k$ gives the nonzero factor $k(2J-k+1)$ since
$k\le J+1$ and the spin is a positive integer here. Hence the
spin-seven two-loop image stays nonzero after any number of
translations at the ratios where the rank calculation applies.

This leaves exactly one fourth image at every integer spin from
six onwards for unequal nonzero real charge magnitudes. The higher
sources into three ghosts have been excluded. I also checked the
complex exceptions conditional on the [special spin-seven
calculation](../../explore/physics/3d-induced-level/special_fourth.md).
At $z^2+1=0$ the count-four two-loop kernels at higher spins are
generated from the spin-seven kernel by translation because the
full classical sources are so generated and the target translations
are injective. The zero fourth image then propagates. At $z=1$
this leaves the higher-count question open and at $z=-1$ the
additional classical generators preclude this propagation. These
comparisons do not determine the higher relative rows.
