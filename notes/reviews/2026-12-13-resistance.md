# Independent check of the two smoothed fourth-order Ward coefficients

The [replay](2026-12-13-resistance.py) starts from the labelled link
shapes and the [prior colour table](../../explore/line-defects/4d-cs-crossing/chambers/gaussian.json).
It recovers the [reduced polynomials](../../explore/line-defects/4d-cs-crossing/chambers/resistance.json)
without importing the resistance code. It uses the **last** admissible
reference spoke, keeps the first half of each test edge, reconstructs
currents by spanning trees, and compares every polynomial by its
sorted coefficient digest. The 35 shapes give 65 marked terms on
seven cores. One core cancels in both channels. The
[bridge contribution](../../explore/line-defects/4d-cs-crossing/chambers/bridge.md)
has the stated positive sign and value.

## Tree currents and powers

Use the [Gaussian formula](../../explore/line-defects/4d-cs-crossing/chambers/gaussian.md#2-the-exact-gaussian-formula)
with its ordered flag convention. Each resistance $a_e$ is the reciprocal
of the original heat. For a graph grounded at a vertex $o$, sum
$\prod_{e\notin T}a_e$ over spanning trees $T$ to obtain the
tree-complement polynomial. The conductance determinant equals this
polynomial divided by $\prod_e a_e$, by the incidence minors. Write
$X$ for the polynomial with all Wilson endpoints distinct, $Y$ for
all endpoints joined, and $H$ for just the two endpoints of the
sign comparison joined. In the constant channel take $H=X$.
The variance of the compared displacement is $H/(2X)$, since the
determinant of the precision form on the equal-coordinate subspace
is the contracted determinant. This follows by a unit triangular
coordinate change using the displacement as one of the coordinates.

Write $J_{e,u}$ for the same tree sum as $Y$ weighted by the signed
traversal of $e$ on the path from $u$ to $o$, and put $J_{e,o}=0$.
Then $J_{e,u}/Y$ is the unit current. Each tree gives the required
divergence. Summing voltage around a cycle gives zero by grouping the
terms by the forest $T-e$. The cycle crosses its cut with zero net
sign and the common weight is $\prod_{k\notin T-e}a_k$.
The same argument works for $X$. In particular a contraction of
two distinct real edge differences divided by $a_e a_f$ is
$$
 \frac{J_{e,\mathrm{tail}(f)}-J_{e,\mathrm{head}(f)}}{2a_fY}.
$$
The numerator here is divisible by $a_f$, since on a tree containing
$f$ the path between its ends avoids $e$. This also explains why no
diagonal covariance term is needed.

After inversion, the heat powers, projective Jacobian and Gaussian
normalization together contribute
$1/(\prod_e a_e\sqrt{XY^3})$. The projective inversion follows by
taking logarithmic ratios, or by fixing one positive coordinate.
Each nonreference edge supplies one difference, paying for its
factor $a_e$ in the denominator. There remains $1/a_0$. The two
real transverse pairs cost $1/(4Y^2)$. At three Wilson slots the
longitudinal pair costs $1/(2X)$. At four slots the sign average costs
$1/\sqrt{\pi XH}$ times a signed path numerator, by the Gaussian
sign formula. The combined power of $\pi$ is $-3$ in both cases.

## Test suppression

A bivalent test subdivides a single resistance into fractions $u,1-u$.
The tree-complement polynomial is unchanged by subdivision at fixed
total. Equivalently, the unit current injected at the test gives the
same currents away from that edge as injections $1-u,u$ at its two
ends. The series law follows immediately by eliminating the test
potential. Its Jacobian contributes the total resistance.

Orient both halves consistently, retaining a minus for each reversal
of an original edge. Both exterior rows reverse together, leaving
only the minus from the corresponding difference. In a nonzero
exterior determinant the two halves omit distinct coordinates.
Swapping the omitted coordinates on those halves negates the
determinant. Indeed, for coordinates ordered as the two distinct
ones and the common one, both common differentials are present,
while the other two must supply the test differentials from their
respective halves. Swapping the two changes the test permutation sign.
The edge-wise sorting signs of the two pairs have unchanged product.

A longitudinal or real transverse difference, after division by
its half-resistance, has equal contractions from either half with
any outside variable of the same type. This is current conservation
at the test. In the real-real case the two halves cannot be paired
to each other since that would omit the same coordinate. The complex
difference has the same property except for the test's own source.
Its outgoing current minus incoming current is **one**. Thus only
terms with one complex difference on each test path remain, each
replaced by the outgoing jump. The check takes the second half as
outgoing and computes the full original incidence determinant there.

The degree-one test is exhausted. The degree-three test leaves two
complex contractions with currents on the other edges. If $p,q$
are the two endpoint current numerators for one contraction and $r,s$
for the other, the multiplicity and split moment give
$$
 6\int_0^1 ((1-u)p+u q)((1-u)r+u s)\,du
 =\frac{(2p+q)(2r+s)+3qs}{2}.
$$
This is the quadrature at $1/3,1$ with weights $3/4,1/4$. Its denominator
is $Y^2$ from the two currents. Together the powers give
$X\sqrt H\,Y^{11/2}$, and the scalar prefactor before colour and
symmetry is $-\epsilon\,2^{-v-1-\mathbf 1_{l=3}}$ after removing
$\pi^{-3}$. Here $\epsilon$ is the ordered flag sign, $v$ the bulk
vertex count and $l$ the Wilson slot count.

After summing over all edge bijections to the least labelled core,
the replay divides out the claimed powers of $Y$ **exactly** and
matches the complete sorted polynomials. For each proper nonempty
edge subset $I$, write $h_X,h_H,h_Y$ for its cycle ranks with the
corresponding endpoint identifications and $m$ for the least total
degree there in a surviving numerator. The strict twice-surplus is
$$
 2|I|+2m-2h_X-h_H-qh_Y>0
$$
for denominator $X\sqrt H\,Y^{q/2}$. The least degree in a tree
polynomial is exactly the cycle rank, since a maximal forest extends
to a spanning tree. Ordering all resistances and using nested
positive ratios simultaneously realizes these minima on every
prefix by greedy tree construction. This checks absolute convergence
for each monomial after the indicated cancellations.

## The bridge

At core index two the independent numerator in the first channel
is $96e(c+d)^2 F$ in the [bridge notation](../../explore/line-defects/4d-cs-crossing/chambers/bridge.md).
The other channel vanishes. Integrating $h$ first costs $2/(5H)$
and leaves the integral over $c+d$ with exponent $-1/2$. The beta
integrals in that variable and $c/(c+d)$ are $4/3$ and $\pi$. Thus
the remaining multiplier after removing $\pi^{-2}$ is
$96\cdot8/(2359296\cdot15)=1/46080$.

The substitution in the bridge proof gives $XT/(fg)=fg(xy+x+y)$.
For $e=1$ the first summand in the numerator after inversion is
$u^2(3xy+x+y-2ux)$, positive on $0<u<y$. Integrating the reciprocal
square in $v$ on $(0,x)$ yields $x/[u(u+x+ux)]$. Including the
second summand by symmetry and then changing $y=xs,u=xsz$ gives
Jacobian $x^2s$, followed by $dx=dr/s$ at fixed $s$. This reproduces
the iterated moments there. The replay independently checks the
last total derivative and endpoint limits $0,4$. The residual
integral is $2-2\int_0^1\log^2(t)/(1-t)\,dt=2-4\zeta(3)$ by a
positive geometric series. Hence the channel pair equals
$$
 \left(\frac{3-2\zeta(3)}{23040\pi^2},\,0\right).
$$

This evaluates one surviving core. It leaves the other integrals
separate. The [receipt](2026-12-13-resistance.json) is reproduced
from this directory with

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-resistance.py | cmp - 2026-12-13-resistance.json
~~~
