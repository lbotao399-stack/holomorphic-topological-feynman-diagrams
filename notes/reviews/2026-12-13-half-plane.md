# Audit of the half-plane weights through order four

The [harmonic boundary calculation](../../explore/circuit-general/topological/boundary-four/README.md)
passes. The [independent replay](2026-12-13-half-plane.py) reads the
fixed-point integers and the final table. Its only import from the
calculation is the list of cone signs to be checked. It does not
recompute the fixed-point integers. I checked their differential
recursion and uniform errors separately below.

## Heat, Fourier and orientation

For one plane or image discrepancy write $X=x_p-x_h$,
$Y=y_p+\sigma y_h$. The integrated row is
$(X\,dY-Y\,dX)/(2\pi(X^2+Y^2))$. At $\sigma=1$ the minus sign
of the reflected image cancels the negation of its vertical variable.
The radial heat density $(X^2+Y^2)t^{-2}\exp(-(X^2+Y^2)/t)$
has integral one by substitution. For fixed choices of all images,
a regular fiber of the direction map contains at most one point,
since the collinearity equations form an invertible affine system
there. The absolute determinant integral is therefore bounded by
the volume of the direction torus. This argument includes the
simultaneous collision and large-coordinate regions.

Take the horizontal Fourier transform with kernel $e^{-ikX}$.
Using the Cauchy transform and its derivative in $k$ gives the row
$$
 -\tfrac12 e^{-|kY|}
       (\operatorname{sgn}(Y)dX+\mathrm i\operatorname{sgn}(k)dY).
$$
This independently fixes the sign without choosing logarithm branches.
There are $2n$ rows and $n$ free frequencies after conservation.
Ground images coincide. For $m$ aerial heads the factor is therefore
$2^{-m}(2\pi)^{-n}\mathrm i^n(-1)^{n(n-1)/2}$ in the interleaved
orientation. Each ground at one supplies $e^{-\mathrm ik}$.
At fixed distinct heights the separate rational terms are absolutely
integrable in the horizontal variables by the strict bridgeless gap
count in the main proof. A bridge isolating $r$ aerial vertices would
require at least $2r-1$ internal edges. This excludes $r\le2$ by
distinct targets. Both grounds are used, so $r<n$. At $r=3,n=4$
the fourth point must go to both grounds, giving an odd stabilizer.
Consequently Gaussian regularization of the horizontal inversion
has a continuous zero-divergence section for every direct case.

Write $B$ for the horizontal incidence, $Y'$ for the undirected
height-derivative rows with the chosen image signs, $S$ for the
diagonal of signs of $Y$, and $D$ for that of frequencies. For an
ordered height chamber let $G$ send the successive height gaps
to the original heights. If $R$ lists the binary circulation rays,
then $RDB=0$ and the real gap matrix is $M=RSY'G/2$. The replay
constructs the rays from inclusion-minimal nonempty binary solutions
of conservation and a rational rank calculation. For chords $W$
complementary to the **last** nonsingular grounded minor of $B$, form
$$
 e=\frac{\det[B,DR^{\mathsf T}]\,|\det R_W|}{\det(RR^{\mathsf T})}.
$$
Replacing $DR^{\mathsf T}$ by arbitrary columns $A$ changes the
last determinant block by $(RR^{\mathsf T})^{-1}RDA$ modulo
columns of $B$. Hence $e=\pm1$ and the direct identity to check is
$$
 |\det R_W|\det[SB,DY']
  = e\,\det S\,\det G\,2^n\det M .
$$
The left side is evaluated by an integer Laplace expansion, before
grouping terms into the transformed kernel. The $2^n$ cancels the
rescaling of the gap measure. At order four this verifies all
7,635,840 determinant identities, including 1,593,676 nonzero
ones, on 11,070 simplices of 7,748 full orientation chambers.

## Contour and volume

After opposite shifts are separated, at fixed positive projective
ratios subtract the asymptotic constant times $r/(r+z)$ before
rotating the ray. The remainder has zero limiting contribution
on both end arcs. The logarithm of the subtracted integral has
imaginary constant $+\pi/2$ for $z=-\mathrm i$, giving $-\pi/2$
after the odd Fourier phase. At even order the real finite part
equals the positive-shift answer. The argument for its absolute
integrability in the main proof is essential. On a generic singular
face the residual real rational function of the shift has only
negative real poles and is bounded at both zero and infinity.
Varying the scale of the homogenizing variable forces this
function to be odd, so it is zero. Analyticity then gives every
missing ratio factor at the corners. The common inward displacement
can thus be applied to the sum.

For the [projective volumes](../../explore/circuit-general/topological/boundary-four/volumes.md)
I checked the cofactor sign by the oriented facet rule. For size two
it gives the derivative of
$\log(A_{11}A_{22}/(A_{12}A_{21}))$. In general moving the velocity
column before the image point changes sign, offset by differentiating
the cofactor relation on the facet. Retaining the parent row sums in
all minors is necessary and agrees with the implementation. Both
regular recurrences follow by substituting $\delta=2/t$ and
$\delta=c(1-t/2)$ into the cofactor identity. For the reversed
division recurrence the largest propagated coefficient has modulus
at most one and the coefficient of the input error at most two.
Discarding its last coefficient is covered by the envelope.

I separately bounded the series using $\log129<5$ and
$\sum_{j<d}j!\le d!$. For the halving step expand the determinant
slope by replacing one row with ones. Every other row gives a
logarithmic coordinate after the affine Jacobian, so its integrated
bound is $\log(1+1/c)$. The initial step has the extra factor
$(t/2)^{d-1}$. For positive logarithmic indices $k$ the normalized
recurrence is $(1+\partial_L/k)P_k=S_k/k$. Its finite inverse
has norm at most $d$ with factorial polynomial weights. Integer
division contributes at most $2^{-84}$ per normalized coefficient.
At $k=0$ zero-constant integration has norm one. The resulting
uniform bound over sizes one through five is
$4{,}488{,}069{,}735{,}780/10^{24}<10^{-11}$.

## Arithmetic and multiplicities

[Banks, Panzer and Pym, Theorem 1.2 and Table 1](https://arxiv.org/pdf/1812.11649#page=5)
apply on the disk with $n$ distinct labeled interior points and
three ordered boundary marks fixed at $0,1,\infty$. The integrand
is absolutely convergent by the direction bound. Twice an aerial
edge is a sum of two normalized logarithmic cross-ratio forms.
For a real target the two coincide. Thus $2^m I$ belongs to the
real lattice with respective denominators $2,24,48,5760$. The
theorem applies to the original integral, regardless of divergent
separate terms in the Fourier calculation.

Using $\pi/4=\arctan(1/2)+\arctan(1/3)$ and rational alternating
bounds, all lattice coordinates with the coarser $10^{-11}$ error
per volume lie within $1/1000$ of a single integer. I also checked
every ordered multiplicity $2^n/n!$ times the size of its sorted
aerial orbit, the two-boundary reflection signs and product
components. At order four there are 160,000 ordered terms, 89,136
with nonzero raw weight. Their least common denominator is 23,040.
The complete [receipt](2026-12-13-half-plane.json) covers the three
earlier orders and all four-vertex terms. In connected diagrams of
this two-observable family order four means three graph loops.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python -B 2026-12-13-half-plane.py | cmp - 2026-12-13-half-plane.json
~~~
