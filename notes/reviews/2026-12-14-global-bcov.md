# Independent check of exactness on doubly soft primary potentials

I checked the [global argument](../../explore/iib-bcov/operator/fusion-general/global.md)
in the conserved symbol complex of the [operator calculation](../../explore/iib-bcov/operator/README.md).
Here $m=2g$ is even and $m\ge6$. In particular the motions used
in the proof are transverse at each slot and sum to zero. The proof
is in characteristic zero.

## Differential and descent in the number of insertions

In the exterior test, let each transverse input vector belong initially
to its own slot. Pull back the five-dimensional volume by addition.
Contraction at the pair being fused corresponds to wedging this
pullback with the linear form $L_{ij}$ in (2), because the two
self-contractions are zero. The other contraction wedges with the
pullback of the fused potential. Ordering the two contractions oppositely
changes every summand by the same sign. Testing input exterior products
of total degree seven tests every coefficient, since these products
span the seventh exterior power of the direct sum. Choosing five lifts
of a basis for addition leaves the two-form on the kernel of addition.
This checks (2), including the longitudinal ambiguity at a fused slot.
For a trace the contraction on motions is
$\sum_{i<j}L_{ij} C_{ij}$. Its next differential cancels on disjoint
pairs by antisymmetry. At $i,j,k$ it cancels by summing
$L_{ij}\wedge(L_{ik}+L_{jk})$ over the three choices.

At $h=m$ the four remaining momenta have generic rank three.
In their frame the complementary two coordinates have to occur
$2m$ times. All $m$ copies of $H$ must be taken on that block and
the output belongs to the three-space. Fixing the output label and
permuting the other three fixes exactly its own line in the
three-dimensional permutation representation modulo constants.
Here evenness of $m$ is essential. This starts the descending argument.

A common row and the longitudinal coefficients on generic hard
momenta are recovered uniquely, since a common covector parallel
to two nonparallel momenta must vanish. A nonsingular maximal minor
therefore recovers the same joint soft divisibility as the hard rows.
This justifies descending **classes**. At the next step each
hard-hard contribution uses the already zero class, and both motions
have zero soft entries. At a hard-soft pair the constant term in
the transferred array is independent of the hard label. The sum of
its terms involving a differentiated motion vanishes by conservation
of the other motion, even when the differentiated motion is on the
paired label. The sole surviving derivative on each soft choice is
the polarized transfer. Summing the $h+1$ choices gives exactly
$(h+1)d\alpha$ at $H=I$. No claim on the soft rows is needed.

## Polynomial integration

The exceptional locus for the differentials of the lengths consists
of a zero vector or a collinear configuration. In five coordinates
its codimension is at least five. Off it, the symmetric square
relation among the wedges with $d\ell_i$ is the entire kernel.
A lift in this symmetric square is unique there and extends by
regularity in codimension one. Thus the remaining cokernel has a
free resolution of length at most two. Localizing at an associated
prime gives depth zero, so the height is at most two. Any torsion
supported on the exceptional locus is therefore zero. This proves
the global wedge division needed for $d\alpha$.

Writing $d\alpha=\sum d\ell_i\wedge\beta_i$ and applying $d$
with two tangent arguments proves the same fibre condition for
$\beta_i$, with coefficient degree down by two. For relative
primitives $f_i$ of these forms, the correct sign is
$d(\alpha+\sum f_i d\ell_i)$, leaving a two-length remainder.
Its coefficients are constant on tangent directions. One can
check descent without a connectedness assumption. For any such
homogeneous coefficient, write its differential in the independent
$d\ell_i$. The multipliers are polynomial by uniqueness off the
exceptional locus, and again constant along tangent directions
by applying $d$. Induct on degree and use Euler contraction. The
result is a polynomial in the lengths alone. The same proof works
in the plane as soon as the collinear locus has codimension at
least two. Ordinary polynomial integration on length space and
then momentum space now gives the asserted homogeneous primitive.

## The apparent inverse-metric pole

I checked the two factors in (5) by first fixing $H$, then
differentiating in the momenta. The two components of
$s^r H\partial F$ are $s$ and $\sqrt s$ times the corresponding
derivatives of the frame polynomial. The motion in (5) pairs
them to the derivative along the chord. For the coefficient of
$u^a$ the endpoint orders exceed the available degree by
$m/2+N-4-a$ when $a\le m/2$. This is positive already at
$N=5$. For $2a>m$, scaling the third coordinate excludes the
coefficient from the two tested components, even with the
$H$ entries included. The use of a third coordinate is important.
Agreement only on collinear inputs would leave a possible common
first component in the gauge at a rank-four metric.

On the plane a reflection of a pair across its sum is included
in (6). For two overlapping pairs the derivative of the
composition at a collinear configuration, in the coordinates
$y_i,y_k$ with $y_j=-y_i-y_k$, has determinant one and trace
$$
 -2+\frac{4x_i x_k}{(x_i+x_j)(x_j+x_k)}.
$$
It has infinite order over the rational function field by
nonconstancy of the trace. Three generic vectors with fixed sum
and fixed lengths have a one-dimensional tangent, since after
fixing the lengths each velocity is a scalar multiple of the
quarter turn. The resulting field extension has transcendence
degree one, so an invariant must be algebraic over the field of
the fixed quantities. In characteristic zero its differential
annihilates that tangent. The triple relations containing a
fixed independent pair span all motions. This gives planar
length descent by the preceding Euler argument.

As an independent check of descent, use the two isotropic
coordinates with lengths equal to the product of the coordinates.
Fix one coordinate of each of the first $N-3$ vectors and let
$P,Q$ be the required two sums on the last triple $i,j,k$.
With first coordinates $x,v,P-x-v$, the remaining equation is
$$
 \frac{\ell_j}{v}+\frac{\ell_k}{P-x-v}=Q-\frac{\ell_i}{x}.
$$
The discriminant after clearing the $v$ denominators is
$$
 \prod_{\pm}\left((P-x)(Q-\ell_i/x)
                     -(\sqrt{\ell_j}\pm\sqrt{\ell_k})^2\right).
$$
Its four simple zeros for generic data show geometric integrality
over the field of the lengths on this open chart. Hence a
polynomial with zero tangent derivative descends rationally.
Every tuple of lengths with at least three nonzero entries is
attained by taking those three last and solving the displayed
equation for generic $x$. Neither forbidden value of $v$ is
a root. Thus a reduced denominator cannot vanish on a divisor.

Finally, if a pole remains after subtracting the planar length
polynomial, the leading coefficient $B$ has positive degree
$2a$ in the four complementary coordinates. The first
component of its common gauge need not vanish. Rather, the
remaining gradient is $-b\,dQ/2$, hence $2aB=-bQ$ by Euler
and $d_y(B/Q^a)=0$. Already one complementary coordinate
can make $Q$ nonzero, while there $B=0$ by planar descent.
This removes the pole. Congruence takes the check to every
generic rank-four symmetric matrix, the smooth dense part
of the only candidate divisor.

## Hard cubic vanishing and lifting

For (7) the remaining number of hard slots is at least four.
A polynomial of determinant weight $m$ with metric degree $j\le m-1$
and gauge gradient after multiplication by $H$ is a length polynomial
at the identity. In the rank-four degeneration it would require
$2^{M-1}$ sign factors of multiplicity $2m-j$ in total degree $5m-2j$.
These lengths really can vary independently in the complementary
coordinates. Choose two fixed conserved scalar tuples whose pairs
are nonzero and span two dimensions, and vary the two dual tuples
subject to conservation. A row dependence in the length map
would make simultaneous scalar multiples of the fixed pairs
equal to a common pair. The choice of pairs forces zero.
The degree contradiction holds already at $M=4$.

For the restricted primitive, use this argument first at $j=h-1$.
Subtracting rows outside the new soft slot shows their longitudinal
coefficients vanish at order zero. This uses two nonparallel
outside momenta. Row $s$ minus the balancing row now kills the
linear term. Repeating the outside subtraction kills the first
derivatives of their longitudinal coefficients as well. The
remaining gradient in the new variable is the scalar $c_s(0)$
times $H^{-1}q$, giving precisely the half in (7).
The coefficient of its squared length in the outside equations
has gauge gradient because the term at $h+1$ is a hard gauge,
including after polarization. This gives the second use of
the vanishing argument, at $j=h$. Both degrees are in range.

The lift before momentum conservation matters. In particular
a depth count relying only on strict inequality of resolution
length and affine dimension would be inconclusive at $N=5$.
On a projective chart with a nonzero slot the corresponding
resolution splits and all other ideals belong to independent
slots. The cubic resolution in degree $j$ has twists
$d-3N-j$. Their $j$-th cohomology for $j>0$ vanishes even
at the top dimension, since $d-3N=2m+h-10\ge2$.
The long exact sequences for successive kernels give the
required surjection. This checks the use of independent
arguments and equivariant averaging.

## Normalization and conclusion

At a single soft slot the unadjusted trace variation has linear
coefficient $qZ_s$ on all hard rows. On the soft row it has
$-qZ_s+mqZ_s$. The second summand follows by applying the
infinitesimal matrix identity for weight $m$ to the independent
lift. The common subtraction in (8) removes one copy on every
row. The coefficient $m-2$ on the longitudinal subtraction
then removes exactly the remainder. At $h$ extractions the
only surviving terms in the hard quotient are the differentiated
fusions with a soft partner. There are $h$ choices, each with
the same polarized contribution and with factor $1/h$ in
the lift. At larger numbers of extractions cubic vanishing
precludes such a term. Finally $h=0$ would require a polynomial
of metric degree $-1$, hence the remainder is a gauge.

This proves existence. For uniqueness take the largest nonzero
number of quadratic slots in the trace. It is at most $m-2$
by the four-hard-slot determinant count. The next extraction
of a difference of hard rows forces the gradient of that
trace symbol to be a gauge after multiplication by $H$.
The sign-factor argument forces zero. Thus the trace has no
kernel. Using the recorded character dimensions the ranks are
$518-18=500$, $213877-2398=211479$ and
$118767557-1005099=117762458$.

This check establishes the algebraic obstruction calculation on
the specified doubly soft primary complex. A use at higher
orders of the effective master equation also requires a proof
that the actual source belongs to this complex and is consistent
there.
