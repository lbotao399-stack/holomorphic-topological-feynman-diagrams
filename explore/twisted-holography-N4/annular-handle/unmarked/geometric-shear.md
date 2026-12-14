# The normal shear on the brane and its unique graded action

The [current test](current-descent.md) uses a nonlinear
transformation of a normal scalar. Is that transformation tied
to the chosen expression for a current? We give a geometric
calculation on the Koszul resolution and a rigidity result on the
physical algebra. Together they make the discrepancy in that
test unavoidable for a symmetry acting by derivations with the
specified characters and classical limit.

Use a volume-preserving elementary change of the three normal
coordinates $w$ fixing the D3 plane. Write $z$ for the arguments
of a displaced polynomial tag $P(z)=m(-z)^{\mathsf T}$.
The geometric vector and its scalar action are
$$
        V=(-1)^d w_j^d\partial_{w_i},\qquad
        Y=z_j^d\partial_{z_i},\qquad i\ne j,\quad d\ge1.       \tag{1}
$$
The coordinate action on the auxiliary tag is $V m$, giving
$-YP$ in displaced arguments. We retain the full matrix color
algebra.

## Geometric lift at the puncture

Use the [unit winding normalization](protected.md) with
tangent bivector $P_{\rm tan}=\xi_{z_1}\xi_{z_2}$ on the two
physical tangent coordinates. In this paragraph $U$ denotes
the angular form, $s=\sum w_i\bar w_i$ and $\bar E$ the barred
radial vector. The [explicit primitive](fourier.md#the-explicit-boundary)
$$
      a_j=s^{-2}\iota_{\partial/\partial\bar w_j}
                       \iota_{\bar E} d^3\bar w,
      \qquad \bar\partial a_j=w_j U
$$
gives $V U=\bar\partial b$ where
$b=(-1)^d w_j^{d-1}\partial_{w_i} a_j$, since $i\ne j$.
Thus the following is a closed lift at flux $N$.
$$
     \widehat V= V + N b P_{\rm tan},\qquad
     (\bar\partial+t\Delta+N\{U P_{\rm tan},-\})
                      \widehat V=0 .
$$
Indeed the flux bracket on $V$ gives $-(V U)P_{\rm tan}$.
Both terms in the lift have zero divergence and the bracket
on the correction vanishes by repeated tangent bivectors.
This is an infinitesimal transformation of the ambient geometry.
Its bracket on an individual normalizable Laurent wave need not
give the action of the corresponding higher current on a local
operator. The [single-slot obstruction](higher.md) still applies.

The distinction already affects indices in degree one. In (1)
the ambient field $-w_j\partial_{w_i}$ differentiates the
normal coordinates in the differential of a moving object.
The scalar action $z_j\partial_{z_i}$ records the inverse motion
of its support under pullback. In the
[linear state comparison](protected.md) the current
$\operatorname{Tr}(\gamma^j\beta_i)/\tau$ is instead represented
by $-w_i\partial_{w_j}$ acting on a Laurent state. Its normal
derivative labels are dual to the coordinate functions. The map
from ambient fields to motions of supports in (1) reverses Lie
brackets, while the action on the pulled-back tag is $-Y$.
We use the simultaneous transformation of the object and the tag
throughout.

## Universal classical brane calculation

On the normal Koszul resolution let $e_l$ be exterior multiplication,
$\theta_l$ contraction and $d_K=\sum_l w_l\theta_l$. Include
the classical differential $Q_0$ on the universal matrix letters
of the odd superfield $C=C(\theta)$ with $Q_0 C=C^2$, independent
of $w$. Tangent jets can be retained as spectators. Use graded
commutators and put
$$
 D=d_K+C-Q_0,\qquad R=[e_j,C]=\partial_{\theta_j}C .
$$
The relations $[e_k,\theta_l]=\delta_{kl}$ imply
$$
 D^2=0,\qquad [D,e_j]=w_j+R,\qquad [D,R]=0,\qquad [D,\theta_i]=0.
$$
In particular the third identity follows by bracketing the second
with $D$. Here $R$ is even. It supercommutes with $e_j$ and
$\theta_i$ because its contraction polynomial contains no
$\theta_j$ and no multiplication generator.

An infinitesimal lift of (1) on the universal module is
$$
 \mathcal V=(-1)^d\left(
      w_j^d\partial_{w_i}+ e_j\theta_i
          \sum_{a=0}^{d-1} w_j^{d-1-a}(-R)^a
                    \right).
$$
At vanishing $C$ this is the spatial change of frame compensating
the variation of the Koszul differential. Indeed it sends $e_i$
to $(-1)^d w_j^{d-1} e_j$ by commutation, as required by
$d_K e_i$ on the generators. On the full universal module,
$$
 \boxed{\displaystyle
 [\mathcal V,D]=(-1)^d\theta_i
   \left(w_j^d-(w_j+R)\sum_{a=0}^{d-1}w_j^{d-1-a}(-R)^a\right)
      =\theta_i R^d.}                                        \tag{2}
$$
No scalar matrices have been commuted past one another. A second
commutator with $\mathcal V$ vanishes. In fact the first term of
$\mathcal V$ differentiates only $w_i$, and the two compositions
of its multiplication term with $\theta_i R^d$ contain $\theta_i^2$.
Thus the finite conjugation has exactly the same linear increment
times the group parameter. In particular the transformed
differential has square zero. The added term contains no $e$ or
$w$ and so is already in the chosen D3 subalgebra.

The coefficient of $\theta_i$ in this increment is $(\gamma^j)^d$.
There is no constant-ghost increment and no change to the other
scalars. This proves the classical substitution of (1), with the
plus sign on the D3 scalar and the opposite sign on the tag.
For a simultaneous geometric symmetry, covariance of an integrated
source is consequently the identity that the action on its D3
variables equals the derivative with tag direction $YP$.

## Lifting invariant derivations without poles

Here is the algebraic fact needed to constrain any quantum lift.
Let $S$ be the polynomial algebra over characteristic zero in
three even and two odd entries per label, the latter exterior,
and $B=S^{\mathfrak S_N}$ for simultaneous permutations.
Every even derivation of $B$ extends uniquely to an equivariant
even derivation on $S$.

For the proof choose one even coordinate and denote its values
by $u_i$. Write $\Delta_u=\prod_{i<j}(u_i-u_j)^2$. On
$\Delta_u\ne0$ use the $N$ power sums
$\sum_i u_i^m/m$, $1\le m\le N$, and for each remaining list
$y_i$ of either parity use the $N$ moments
$\sum_i u_i^p y_i$, $0\le p<N$. These generate the invariant
algebra localized at $\Delta_u$. Indeed solve for the $y_i$
by the inverse Vandermonde matrix. In a substituted invariant
multiply by enough powers of $\Delta_u$ to clear all denominators.
Average the coefficients of the resulting polynomials in $u_i$
under permutations, leaving the invariant moments fixed. They
are symmetric polynomials and therefore polynomials in the power
sums, by Newton's identities. This argument also works when the
moments anticommute, with their order kept fixed.

A derivation of the invariant algebra first gives the variations
of the $u_i$ by solving the Vandermonde system for the power sums.
For the remaining generators subtract
$\sum_i p u_i^{p-1} y_i\,\delta u_i$ from the variation of each
moment, then solve the same system for $\delta y_i$.
These values define the unique extension on this chart by the
generation just proved. Choose a second even coordinate $v$ and
repeat the calculation. Both extensions agree on the common chart
by uniqueness. The coefficients in the exterior basis have
denominators dividing powers of $\Delta_u$ on the first chart
and powers of $\Delta_v$ on the second. These discriminants are
coprime in the even polynomial ring, so the coefficients are
polynomials. This proves extension globally. Permutations preserve
the extension by uniqueness. For a formal parameter fixed by the
derivation the same proof works coefficient by coefficient.

## Rigidity of the quantum action

The [minimum derivative theorem](../perpendicular/ghost_period.md)
identifies the relative row with $B$ over the formal loop ring.
Its ordinary product also agrees on representatives with the
marked quantum product. Indeed neither input has any top or
partner letters, so the [positive product bound](../../../../sources/LLC_main.tex#L349)
is zero. Thus a symmetry of this physical multiplication acts
infinitesimally by a derivation.

For the character convention, a letter with odd index set $I$
has ghost number $1-|I|$, and $\hbar$ has ghost number $-2$.
Let $w_l$ count occurrences of odd index $l$ in a word, $p_1,p_2$
the two tangent Taylor totals, and $r$ the power of $\hbar$.
The three normal and two tangent degrees are
$$
                    (w_l+r)_{l=1}^3,\qquad (p_b-r)_{b=1}^2 .
$$
They are conserved by the [fan count](../../finiteN_k2/quantum-brane/README.md#quantum-comparison-with-the-physical-complex).
The sum of the tangent degrees minus total ghost number is the
excess. Thus preserving tangent degrees and ghost number preserves
the minimum row in the relative theory. The Wick description
respects these characters. A Wick pair removes two scalar entries,
divides by a difference of the third and contributes a loop
parameter and one of each ghost jet.

Suppose an even action on the relative physical algebra fixes
$\hbar$, preserves ghost number and tangent degrees, and is an
infinitesimal symmetry of its multiplication. Assume regularity
in nonnegative powers of $\hbar$ and the normal character shift
$d\mathbf e_j-\mathbf e_i$ of (1), where $\mathbf e_l$ denotes
the $l$th normal weight. Then **there is at most one action on
the minimum row with the classical limit (2)**.

Indeed lift the induced derivation of $B$ by the previous argument.
The lift has the same character by uniqueness under conjugation
by normal rotations. A scalar generator of species $l$ has
normal degree $\mathbf e_l$, and an odd generator has zero
normal degree. The coefficient in order $r\ge1$ on the scalar
would need polynomial degree vector
$$
      \mathbf e_l+d\mathbf e_j-\mathbf e_i-r(1,1,1).
$$
Its $i$th entry is negative. For an odd generator the
$\mathbf e_l$ is absent and the same exclusion holds.
No positive-order change in these coordinates is possible.
In fact agreement on the classical commuting scalar family alone
suffices. The odd generators cannot change even at order zero
by the negative $i$th degree. In order zero the scalar generators
cannot acquire ghost jets by ghost number. Their variation is
determined from invariant scalar polynomials by the Vandermonde
calculation. On a diagonal scalar triple each eigenline with
values $a$ has differential contracting against $w+a$, supported
at $w=-a$. Pulling back by $w_i\mapsto w_i+t(-1)^d w_j^d$
places the support at $w_i=-a_i-t a_j^d$ with every other
coordinate fixed. Hence the geometric change on these eigenvalues
alone forces (1), independently of a choice of extension off
the commuting family. The classical limit thus specifies the
entire derivation. This holds at every rank, including on the
coincident-color locus. The
[actual current bracket](current-descent.md#the-current-on-arbitrary-words-in-the-minimum-row)
realizes the substitution there. The same spoke count applies
for any $d$ since the current still has exactly one partner.

In particular preserving the stated structure leaves no independent
quantum modification of the shear action to cancel the
[measured discrepancy](current-descent.md#exact-difference-for-one-auxiliary-copy).
For a source covariant under these geometric transformations the
fixed-size selection proof there applies. Its remaining assumptions
on the source, including auxiliary frame covariance at $k\ge2$,
are still needed. This result rules out a repair by changing just
the graded symmetry action on this physical algebra. It does not
construct the dynamics of an auxiliary sector or a dictionary for
general bulk fields.

## If absolute ghosts are allowed in the action

There is a second rigidity argument on the image of the minimum
row in absolute cohomology. It does not assume that the symmetry
preserves this image. Here assume the action on absolute cohomology
is a derivation of the physical product, has the classical limit
(2) on the invariant minimum row, and obeys the character rule in every
linear frame in which the given shear has form (1). The full
normal linear equivariance of a family of shear actions suffices.

Use the graded symmetrized traces of
$\ell(\gamma)^p X^u Y^v$ for linear forms $\ell$, with $p\ge0$
and $u,v\in\{0,1\}$. Here $X,Y$ are the two first ghost jets.
By polarization of the even letters and the minimum-row basis
theorem these traces generate the whole image.
If $\ell$ annihilates the target vector $\partial_i$, the
input has no index $i$, so the output would have negative
normal degree and is zero. Otherwise choose $\ell$ as the
target coordinate, retaining $z_j$ as the source coordinate
and choosing the third coordinate to annihilate the target
vector. The field remains a shear up to a scalar coefficient.
Now the third normal degree of the output is zero.
No positive power of $\hbar$ is possible in that sector even
in the presence of the constant ghost, since every letter
has nonnegative normal degrees. The differential in the sector
is purely classical by the same character rule. The action on
this generator is fixed by (2). Products are therefore fixed
as well. On representatives without partners or top letters
the physical product is ordinary, as above.

In particular the baseline source for the discrepancy (2) of the
[current calculation](current-descent.md#exact-difference-for-one-auxiliary-copy)
belongs to this image. Its class equals the symmetrized
cycle expression for $f=\mu+z_1 z_2$ since the two use the
same Wick value and the quadratic determinant has no connected
correction. Thus mixing in absolute ghost classes cannot remove
that discrepancy under these hypotheses either. This argument
uses the classical limit on the indicated generators, whereas
the relative result required only the action on commuting
scalar values.

## Checks

The [replay](geometric-shear.py) realizes all eight odd-index
slots on the exterior algebra tensored with a graded matrix
space of dimension two in each parity. It tests the full
$32\times32$ identity (2) and the second commutator for all
six ordered directions through degree ten. The differential
on the coefficients uses $Q_0R=C^2 e_j-e_j C^2$.
Three different Vandermonde charts recover 4,836 prescribed
variations through twelve colors. Compare the
[record](geometric-shear.json) in this directory.

~~~sh
python3 -B geometric-shear.py | cmp - geometric-shear.json
~~~
