# Which genuine punctured fields give a finite scalar source?

There is a distinction between the
[formal angular moment problem](bulk-moments.md) and an actual
field on the complement of finitely many normal points. In
the latter setting **affine scalar probes alone suffice**. No
bound on their degree in the source parameter, no specified
local pole orders and no heat prescription are needed. The
extra condition is regularity of the response as the scalar
on a line passes through zero. We make that condition precise,
prove its converse and give a sharp finite test with bounded
multipole order.

## Geometric data

Let $S$ be a finite subset of normal $\mathbb C^3$ and take a
smooth $\bar\partial$-closed $(0,2)$ form $H$ on its complement.
The associated fivefold field is $H P_{\rm tan}$, with no
tangent dependence. We work on specified representatives so
that the locations of the points have a meaning. The
[dipole limitation](bulk-cycle.md#the-cohomological-range-of-the-measurement)
still applies in the quotient at fixed flux. For a point $a\in S$
and a function $f$ holomorphic near $a$ put
$$
 \Lambda_a(f)=\frac1{(2\pi\mathrm i)^3}
       \int_{|w-a|=r} f(w) H(w)\wedge d^3 w,\qquad
             n_a=\Lambda_a(1),\qquad \sum_{a\in S}n_a=N .
$$
Use outward orientation and a radius $r$ small enough to exclude
the other points. The sign is fixed by
$\Lambda_a(1)=1$ for $H=U(w-a)$ in the
[unit angular convention](../../annular-ward/backreaction.md#1-the-bulk-boundary-condition).
Stokes gives radius independence and the annulus formula (1)
of the [closed calculation](bulk-cycle.md). One affine probe
$\ell(w)=c+b\cdot w$ gives the germ at $t=0$
$$
                   D_\ell(t)=\exp\sum_{a\in S}
                                  \Lambda_a(\log(1+t\ell)).
                                                               \tag{1}
$$
An affine function is separating here when the values $\ell(a)$
are nonzero and pairwise distinct.

**Theorem.** The following two conditions are equivalent.

1. For a Zariski dense set of separating affine functions the
   germ (1) extends as a single-valued holomorphic function
   through all the points $t=-1/\ell(a)$, after continuation
   from zero on the complement of these points.
2. The local functionals are
   $\Lambda_a(f)=n_a f(a)$ on all holomorphic germs, where each
   $n_a$ is a nonnegative integer.

In particular the rank and source then have the exact form
$$
          \sum_a n_a=N,\qquad
          D_\ell(t)=\prod_a(1+t\ell(a))^{n_a},\qquad
  \exp\sum_a\Lambda_a\log\det(I+t m)
            =\prod_a\det(I+t m(a))^{n_a} .                     \tag{2}
$$
The last equality applies to arbitrary polynomial matrix tags.
For meromorphic extension instead, the same equivalence holds
with signed integers. A term with zero weight need not belong
to the support of the measured charge.

### Proof

Write $L_a(w)=b\cdot(w-a)$. For every small fixed radius
$r>0$ there is a finite $C_{a,r}$ independent of $d$ such that
$$
               |\Lambda_a(L_a^d)|\le C_{a,r}(r\|b\|)^d .
$$
This uses only smoothness on that particular sphere. Since
$r$ is arbitrary, the function
$$
              G_a(z)=\sum_{d\ge1}\frac{(-1)^{d-1}}d
                                   \Lambda_a(L_a^d) z^d
$$
is entire, even for a form with an essential singularity. On
a sufficiently small sphere the logarithm expansion is uniform
for $t$ near zero. Hence
$$
  D_\ell(t)=\prod_a\left[(1+t\ell(a))^{n_a}
               \exp G_a\left(\frac{t}{1+t\ell(a)}\right)\right].
                                                               \tag{3}
$$
This also provides the analytic continuation on the complement
of the stated points. Only the factor at $a$ has monodromy about
its own point. Single-valuedness requires $e^{2\pi\mathrm i n_a}=1$,
so $n_a$ is integral.

Near that point the other factors are holomorphic units. Removing
them and the integral power in (3), the exponential of $G_a$
must be meromorphic at infinity, since $z=t/(1+t\ell(a))$
has a simple pole. An entire function meromorphic at infinity
is a polynomial by the Cauchy estimates. The polynomial has no
zeros, so is constant. It follows that $G_a=0$ as $G_a(0)=0$.
Holomorphic extension now gives $n_a\ge0$.

For each $d$ the homogeneous polynomial $\Lambda_a(L_a^d)$
in $b$ therefore vanishes on a dense set, hence identically.
Its multinomial coefficients give every moment of exact order
$d$ at that point. The Taylor series of a holomorphic germ
converges uniformly on a sufficiently small sphere, proving
condition 2. Conversely the local evaluation rule immediately
gives (2) and condition 1. The same proof allows poles for
negative weights in the meromorphic case.

These conclusions also describe the **Dolbeault class**. In a
small punctured polydisc centered at $a$ take the three opens
on which a chosen coordinate is nonzero. All nonempty
intersections are products of discs and punctured discs, so the
Dolbeault calculation is the Čech calculation for holomorphic
functions on this cover. In the triple Laurent expansion, terms
with some nonnegative exponent extend to the corresponding
double intersection and drop out. Splitting the convergent
series according to the first such exponent performs this
subtraction on the whole series. Each remaining coefficient
with exponents $-1-\alpha_i$ is the ordered Cauchy integral
against $(w-a)^\alpha$, equivalently the linking moment above.
This equivalence also follows by applying the unit angular
comparison and differentiating, with finite Laurent sums first
and normally convergent series on smaller annuli. Thus the
condition gives locally the class $n_a U(w-a)$. These local
classes determine the global one by the open cover of
$\mathbb C^3$ by its punctured complement and disjoint small
polydiscs, since the polydiscs and $\mathbb C^3$ have vanishing
positive holomorphic cohomology.

### A separate local integrability criterion

If $H$ is locally integrable on the whole normal space, the
positive-order moments vanish even before assuming anything
about (1). Choose a fixed annular cutoff scaled to radii $r,2r$.
Its derivative is bounded by $C/r$. For a homogeneous polynomial
$f$ of degree $d\ge1$ in $w-a$, the absolute annular integral
is bounded by
$$
 C_f r^{d-1}\int_{r\le|w-a|\le2r}|H(w)|\,d^6w .
$$
This tends to zero and the integral computing $\Lambda_a(f)$
is independent of $r$. In particular if the fluxes are given
as nonnegative integral winding numbers, local integrability
already suffices. Conversely any such measurement has a locally
integrable representative since $|U(w-a)|$ is bounded by a
constant times $|w-a|^{-5}$ in six real dimensions.

## A sharp number of affine probes

Suppose that at each point the moments on homogeneous polynomials
about that point vanish above order $d\ge1$. Exactly
$\binom{d+2}2$ separating probes suffice, and in general fewer
cannot certify regularity. Use the directions $(a,b,1)$ for
nonnegative integers $a+b\le d$. One common generic invertible
linear substitution makes every direction separate the given
finite set. Indeed each forbidden coincidence is the zero set
of a nonzero linear polynomial in the substitution entries.
Choose the constant terms to avoid all zero values. Evaluation
on these directions is injective on homogeneous forms of each
degree at most $d$, since after dehomogenization the triangular
grid determines all polynomials of degree at most $d$ by the
basis $\binom{x}i\binom{y}j$, $i+j\le d$. The proof of (3)
then recovers all moments.

Conversely fewer directions admit a nonzero homogeneous form
of degree $d$ vanishing on them. At one puncture choose the
order-$d$ moments giving that polynomial in the preceding power
test, by dividing the monomial coefficients by their multinomial
factors. Such a change is realized by a linear combination of
order-$d$ derivatives of the angular form, by
[the residue formula](bulk-cycle.md#normalization-and-pairing).
It does not change the prescribed integral flux or any tested
response, yet some other affine probe has an essential singularity.
For the centered sector one can use this sharpness argument at
every $d\ge2$. Without an order bound no finite collection of
directions suffices.

### Finitely many Taylor coefficients suffice at bounded order

Write $K=|S|(d+1)$. For each of the preceding affine functions
one needs just the vanishing tests
$$
                 [t^r]D_\ell=0\qquad (N<r<N+K).                \tag{4}
$$
To prove this put $c_a=\ell(a)$,
$B(t)=\prod_a(1+t c_a)^{d+1}$. Equation (3) gives
$$
 \frac{D'_\ell}{D_\ell}
  =\sum_a\left(
    \frac{n_a c_a}{1+t c_a}
    +\sum_{j=1}^d\frac{(-1)^{j-1}\Lambda_a(L_a^j)t^{j-1}}
                            {(1+t c_a)^{j+1}}\right)=\frac{A(t)}{B(t)} .
$$
The polynomial $A$ has degree at most $K-1$ with leading
coefficient in that degree equal to $N[t^K]B$, since every
higher-moment term starts at inverse degree two at infinity.
Let $P$ be the Taylor polynomial of $D_\ell$ through degree
$N$. The highest possible power in $BP'-AP$ cancels. Thus
its degree is at most $N+K-2$. But (4) and the differential
equation give vanishing through that degree. Consequently
$P$ solves the same equation with $P(0)=1$. Since $B(0)=1$,
coefficient recursion gives $P=D_\ell$. The analytic criterion
on the finite grid now proves (2). Conversely (2) implies (4).

The length $K-1$ of the consecutive gap cannot be shortened
uniformly, even allowing every affine direction. Take one
point at zero, $d\ge2$ dividing $N$, and a single extra
nonzero local moment on $w_1^d$. For each affine probe the
series has the form
$$
      (1+t c)^N\exp\left(h\left(\frac{t}{1+t c}\right)^d\right)
$$
with $h$ nonzero for a generic direction. Each exponential
term of index $j\le N/d$ contributes a polynomial of degree
at most $N$. The next term first contributes in degree $N+d$
with coefficient $h^{N/d+1}/(N/d+1)!$. All the earlier
omitted coefficients vanish.

## Actual fields and formal displaced families

At the original single puncture, condition 1 therefore leaves
only the class of $N U$ for an actual normal form. In particular
the affine counterexamples in the
[formal moment calculation](bulk-moments.md#one-quadratic-direction-can-fail)
do not satisfy the analytic decay used here.

At finitely many points (2) gives moments
$M_\alpha=\sum_a n_a a^\alpha$ by measuring on a sphere
surrounding the cluster. Indeed apply Stokes on the complement
of disjoint small balls inside that sphere. Moving the points
to $\epsilon a$ gives outer moments $\epsilon^{|\alpha|}M_\alpha$.
Conversely an array of complex moments has a realization with
these scaled outer moments by such actual fields for a nonzero
$\epsilon$ precisely when it satisfies the
[finite-rank criterion](bulk-moments.md#the-exact-ring-including-nilpotent-tests).
In one direction divide the finite point coordinates by
$\epsilon$. In the other take the sum of unit angular forms
at the scaled points. The centered condition is simply
$\sum_a n_a a=0$. This describes how formal derivative modes
arise by collision while the exact separated sources remain
locally integrable.

Regularity through zeros, or the alternative integrability and
charge hypothesis, is essential. Even a fixed positive integer
total flux permits adding an angular derivative at the single
puncture. The homogeneous punctured equations on these primary
fields do not exclude it. The equivalence class specified here
uses no mixed heat prescription, but the equations by themselves
do not require regularity of every affine determinant probe.

## Exact replay

The [program](bulk-support.py) checks triangular grids through
degree ten after an invertible change of directions. It compares
their determinants with the product of factorials on the
untransformed grid times the determinant on degree-$d$ powers.
The latter equals the coordinate determinant to the power
$\binom{d+2}3$, first on diagonal matrices by counting the
exponents and then by polynomiality. Omitting the last direction
is detected by the homogeneous form
$\prod_{r=0}^{d-1}(x-rz)$ on the original grid.

For one through five points and orders one through four the
program constructs the $K$ by $K$ matrix of powers $\ell^n$
for $0\le n<K$ on the zeroth through $d$th moments at each
point. Its entries are $\binom n j c_a^{n-j}$ for $j\le n$
and zero otherwise. These are the divided Taylor coefficients.
The measured determinant is
$\prod_{a<b}(c_b-c_a)^{(d+1)^2}$ for the given order of points,
also obtained by taking the evaluation Vandermonde determinant
and coalescing $d+1$ arguments per point after dividing out
the within-point factors. The program checks the full Taylor
gap on integral point data and detects a highest derivative
in every case. Another 24 tests attain the consecutive-gap
bound. Reproduce the [record](bulk-support.json) here.

~~~sh
python3 -B bulk-support.py | cmp - bulk-support.json
~~~
