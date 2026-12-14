# Two vacancies, with no lower cutoff on the odd powers

Use the [completed six-point integral](bond.md) with $p_{04}=p_{15}=0$.
The rim powers are odd signed integers, and the other powers are
strictly positive even integers. Keep the balancing and strict
convergence inequalities in that definition. Include all dihedral
images and exchange the two central labels freely.

**Theorem.** There are 386,304 labelled tuples in 25,706 orbits.
Their rational span, already on the 869 orbits with $p_{01}<0$ in
this orientation, equals
$$
 \sqrt\pi\ \operatorname{span}_{\mathbb Q}
 \left\{1,\pi^2,\zeta(3)-\frac{2}{21}\pi^2\log2,
          4\beta(4)+\frac{\pi^2}{6}\beta(2)\right\},
 \qquad \beta(s)=\sum_{j=0}^{\infty}\frac{(-1)^j}{(2j+1)^s}.
$$
An invertible rational coefficient matrix suffices for this equality
even if some of the constants are dependent.

The [spoke reduction](spoke.md) only used this boundary for
$p_{01}>0$. The new issue for $p_{01}<0$ is that the individual
spherical transform of this edge has no convergence strip at low
degrees. Continue the harmonic parameter of the **combined radial
integral** instead. The continuation in the next two sections works
also in any odd dimension $2q\ge3$ for a strictly integrable cycle with
one positive integer rim power and all other rim powers nonintegral
half-integers below $q$. The explicit coefficient and counting
claims here are in dimension 13.

## Continue at fixed angular degree

Make the same reflection as in [the four-ring branch](spoke.md).
At 4 pair $(1,2)$ with $(3,5)$. Its incident powers are positive.
Take the ring $0,1,4,5$ and fixed points 2 and 3. Write $\beta_i$
for the ordinary rim powers in cyclic order, $\gamma_i$ for
the powers to the origin and
$$
 \lambda=q-1,\qquad D_i=\lambda-\beta_i,\qquad
 c_i=\sum_{j=0}^i(2q-2\gamma_j-\beta_{j-1}-\beta_j).
$$
In the general cycle let $m$ index the last edge starting at zero.
It carries the positive integer power $f/2=\beta_m$. One has $c_m=0$.
The strict radial cuts give
$$
                    |c_i-c_j|<\beta_i+\beta_j\quad(i\ne j).
$$
Indeed translate the log radii in the arc between edges $i,j$
together to either infinity with the other positions fixed. The
two crossing kernels give the two powers on the right. A nonnegative
growth rate in either direction would contradict convergence even
on an open set of bounded relative radii and separated directions.
Such a test can always fix a radius off the translating arc by
the common scale invariance.

At degree $n$ set $s=\lambda+n$. At log gap $v$ each nonintegral
half-integer edge has the [terminating eigenvalue](../aligned/README.md)
$$
 k_i(s,v)=\frac{\Gamma(q)}{\Gamma(\beta_i)}
 \sum_{a=0}^{D_i}
 \frac{(-1)^a\binom{D_i}{a}e^{-(s-D_i+2a)|v|}}
      {\prod_{b=0}^{D_i}(s-D_i+a+b)} .
$$
The Rodrigues derivation uses differentiation of a smooth kernel for
$v\ne0$, so negative powers are allowed. These factors are meromorphic
in $s$ with no pole at the required half-integers. For the final edge
use the [gamma-ratio transform](../unaligned/one.md). Its inverse is
a constant times the convolution of
$$
 \mathbf1_{y>0}e^{-(s-D_m)y}(1-e^{-2y})^{D_m}
$$
and its reflection. This follows by the beta substitution $t=e^{-2y}$,
with the constant fixed by the displayed transform in that calculation.
This representation continues the final eigenvalue for
$\operatorname{Re}s>D_m$. At the origin it is locally bounded except
for at most a logarithm when $D_m=-1/2$.

Multiply the tilted eigenvalues $e^{c_i v_i} k_i(s,v_i)$ on
$\sum_i v_i=0$ and integrate the independent gaps. Pair every
positive length with an equal amount of negative length, by splitting
the gaps if needed. Each pair uses distinct edges, so the strict cuts
give uniform exponential decay in a neighbourhood of
$\operatorname{Re}s\ge\lambda$, locally away from the finitely many
rational poles. This proves meromorphic continuation from large
$\operatorname{Re}s$ and regularity at every $s=\lambda+n$.

## What replaces the empty strip

Set $h=2q-f$ and
$$
 P_\pm=\{\beta_m-\beta_i\pm c_i-2a:
              0\le i<m,\quad 0\le a\le D_i\}.
$$
For large real $s$ all bilateral transforms exist. The formula for
each terminating kernel follows by partial fractions directly in
the transform variable, so it holds for continuous $s$ on that
half-line. Following [the inverse Mellin calculation](../unaligned/one.md),
the degree term apart from its common multiplier and harmonic
multiplicity is
$$
 \int_0^1 t^{s-1}G_+(t)G_-(t)\,dt.
$$
Here, after partial fractions in each list, a pole $r$ with order
$i$ contributes its partial fraction coefficient times
$$
 t^{-(D_m+r)/2}
 \int_t^1 z^{r/2-1}(1-z)^{h/2-1}
       \frac{\log^{i-1}(z/t)}{(i-1)!}\,dz
$$
to the corresponding $G$. The two factors $1/\Gamma(h/2)$ are
included in the common multiplier. At $t=1$ retain the complete
lists until after summing.

At $t=0$ each paired term with poles $r,u$ has leading power
bounded by
$t^{s-1-D_m-(\max(r,0)+\max(u,0))/2}$ times logarithms on the real
axis. Each individual pole is less than $f$ by the radial cut with
the last edge. A pair with $r+u\ge f$ therefore has both poles
positive. Its two entries must come from the **same** edge $i$ by
the distinct-edge cuts. They are simple, since an entry from a
different edge at the same pole would also violate a cut. Thus
$$
 r+u=f-2\beta_i-2(a+b),\qquad
 \lambda+n-D_m-(r+u)/2=n+\beta_i+a+b\notin\mathbb Z .
$$
Only the product of the two constant upper beta integrals can
cause divergence. The omitted tails start at $t^{r/2},t^{u/2}$,
respectively, and the individual strict bounds suffice for all such
terms. In particular no logarithmic resonance occurs. Continuing an
integral of $t^{s-1-A}$ at a nonzero exponent $s-A$ gives exactly
its constant term under a lower cutoff. Subtracting finitely many
such powers therefore evaluates the meromorphic continuation at all
the desired degrees.

Only finitely many degrees need this subtraction. At all larger
degrees the two inverse factors before partial fractions are
positive convolutions. At distinct radii the angular series is
smoothly convergent, and the terms eventually have a common sign
independent of the radii. In fact integration by parts against the
Gegenbauer Rodrigues formula gives the sign of
$\prod_i(\beta_i)_n$, constant for sufficiently large $n$.
Each exceptional low degree is integrable by the strict radial cuts.
Consequently monotone convergence applies after removing the initial
terms, both on the radial side and for the inverse integrals. Sum the
harmonic multiplicities by $(1-t^2)/(1-t)^{2q}$ and take the single
constant term at zero. This procedure evaluates the original
convergent integral.

## Exact finite arithmetic in dimension thirteen

The [verifier](signed_spoke.py) uses the pole lists and common factor
of the [positive calculation](spoke.md). It checks multiplicities
at most two. At $t=\cos^2\theta$, the extra upper constants only
arise for positive simple $r,u$ of opposite parity. Each inner
primitive consists of trigonometric polynomials, with at most a
linear term in $\theta$ for the odd pole. For $b<0$ an upper
primitive $\sin^a\theta\cos^b\theta$ times $1$ or $\theta$ contributes
the coefficient of $y^{-b}$ in
$$
 (1-y^2)^{a/2}\quad\text{or}\quad
 (1-y^2)^{a/2}(\pi/2-\arcsin y)
$$
respectively, with $y=\cos\theta$. This constant is unchanged by
using the square root of the Mellin cutoff. All other reductions are
the same [rational word identities](../unaligned/one.md). In particular
the two coefficients of $\zeta(3)$ and $\pi^2\log2$ satisfy
$2a+21b=0$ exactly.

For exhaustion, the three other incident powers at 0 sum to at most
$12+11+12$, hence $p_{01}\ge-9$. Enumerate $p_{01}$, both diagonals,
and $05,14,45,24$. Incident sums fix every other exponent. All signed
odd entries are retained without any extra cutoff. For every orbit
the replay compares both orientations, equivalently reflecting at
4 or at 5 with the corresponding change of fixed points. The
[receipt](signed_spoke.json) gives four rational witnesses from the
negative $01$ family and bounds the minimum of $J/\sqrt\pi$ using
the same rational intervals as in [the spoke audit](spoke.md).
There are 42,771 further strict divergence checks with centre 2
and infinity 3, including 1,290 involving negative $01$ in at least
one row. These extra checks touch 826 of the 869 negative orbits.
The direct angular calculation covers every orbit.

~~~sh
python3 -B signed_spoke.py | cmp - signed_spoke.json
~~~
