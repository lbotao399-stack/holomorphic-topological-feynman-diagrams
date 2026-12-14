# Removing the nonlocal quadratic remainder at zero heat length

Use the [combined solution](forward.md#one-positive-length-solution-with-both-initial-values)
and its degree in $\tau$. Its order-zero data at infinite time
have so far been set to zero. In the quadratic gauge sector that
choice leaves a **nonlocal** remainder at zero time. We give
explicit free-closed data at infinity that make this entire
quadratic limit local. The local term cancels a curvature
contribution to the Ward identity.

We work on $\mathbb P^3$ with the compactification boundary
condition. Write $\omega=(i/2)\partial\bar\partial\log\sigma$
for the Fubini–Study form, $\sigma=\sum|Z_j|^2$ and
$d\nu=\omega^3/\pi^3$ for probability volume. A regular gauge
form $X$ has coefficients in $\mathcal O(-2)$. The physical
form $\alpha=F X$ has scalar coefficients, where $F=Z_0Z_1$.
For now strip off the Lie algebra factors. Write $W$ for the
[uncut ordered bubble](radial.md) in the [short-time prescription](radial_uv.md).
This is the angular principal value of the unshifted supertrace.
We use exterior forms in the usual order, so on ordinary forms
$\partial\bar\partial=-\bar\partial\partial$.

## The exact local Ward value

For any smooth function $f$ and $(0,1)$ form $\beta$ on the
compact space, even without divisor conditions, one has
$$
 \boxed{\displaystyle
 W(\bar\partial f,\beta)
 =\frac1{18}\int g^{i\bar j}(\partial_i f)\beta_{\bar j}\,d\nu
 =\frac{i}{12\pi^3}\int\partial f\wedge\beta\wedge\omega^2.}       \tag{1}
$$
The pairing on the right is complex bilinear. In particular this
can be nonzero even on two exact inputs.

**Proof.** Fix the second input point, put it at the origin and
write the first as $[1:u]$ with $r=|u|$. Use the radial frames
there. The overlap is $x=(1+r^2)^{-1}$. In the two frames the
first antiholomorphic directions are the conjugate of $u/r$ at
the origin and $(1+r^2)$ times that direction in the affine
coordinates at $u$. Indeed the moving representative is
$(\cos\theta,\sin\theta\,u/r)$ with $\tan\theta=r$.
By (1)–(3) of the radial calculation the trace multiplier of the
two components is
$$
     2(1-x)\left(\frac{x}{9(1-x)^6}
                -\frac{(1+x)^2}{36(1-x)^6}\right)
               =-\frac1{18(1-x)^3}.
$$
Use $d\nu(u)=6\,d^6u/(\pi^3(1+r^2)^4)$. At the fixed point
the inner integral is therefore
$$
 -\frac{1}{3\pi^3}\lim_{\epsilon\downarrow0}
 \int_{r>\epsilon}
 \frac{\bar u_i\bar u_j}{r^8}\,\beta_{\bar i}(0)
                       \partial_{\bar u_j} f(u)\,d^6u .             \tag{2}
$$
Repeated indices in this calculation are summed over the three
affine coordinates. The cutoff is exactly an overlap cutoff.
For any smooth first input the constant Taylor term integrates
to zero by phase, and the Taylor remainder is locally integrable,
uniformly over the choice of center. For the exact input use
$$
      \sum_j\partial_{\bar u_j}
             (\bar u_i\bar u_j/r^8)=(1+3-4)\bar u_i/r^8=0 .
$$
At infinity the boundary integral is bounded by a constant times
$r^{-1}\|f\|_\infty$. At the inner sphere its oriented normal
factor for the Wirtinger derivative is $-u_j/(2r)$.
Before the prefactor in (2) this gives
$$
 -\frac{\beta_{\bar i}(0)}{2\epsilon}
      \int_{|v|=1}\bar v_i f(\epsilon v)\,dS(v)
 \ \longrightarrow\
 -\frac{\pi^3}6\,\beta_{\bar i}(0)\partial_i f(0).
$$
The surface measure is $\pi^3$ and the diagonal second moment
is $1/3$ in probability measure. This proves the first equality.
The second follows in a unitary coframe from
$\partial f\wedge\beta\wedge\omega^2
  =2g^{i\bar j}(\partial_i f)\beta_{\bar j}\,\omega^3/(3i)$.

For example, let $p_i=|Z_i|^2/\sigma$ and $f=(p_0p_1)^k$ for
an integer $k\ge1$. Then $\bar\partial f$ is a regular physical
input because $f/F$ extends smoothly. Put
$M(a,b)=6a!b!/(a+b+3)!$. The complete ordered answer is
$$
 W(\bar\partial f,\bar\partial f)
   =\frac{k^2}{18}\left(2M(2k-1,2k)-4M(2k,2k)\right)
   =\frac{k}{6}M(2k,2k)>0.                                    \tag{3}
$$
Indeed the inverse metric pairs the derivatives of $p_i,p_j$
to $\delta_{ij}p_i-p_i p_j$, by differentiating the homogeneous
ratio on the unit sphere in the horizontal directions. Thus
the pairing for $f$ is $k^2 f^2(1/p_0+1/p_1-4)$. The moments
are the probability version of the [volume integral](modes.md#open-edge).
At $k=1$ this gives $1/1260$.

## A regular primitive using the two divisors

On the complement of the divisors set
$$
 \Theta=\frac{i}{4}\partial\log\|F\|^2\wedge\omega,\qquad
                \|F\|^2=|F|^2/\sigma^2 .
$$
There $\bar\partial\Theta=\omega^2$ and $\partial\Theta=0$.
On physical inputs $\alpha=FX,\ \beta=FY$ of total Dolbeault
degree two define
$$
 J(\alpha,\beta)=\int\Theta\wedge\alpha\wedge\partial\beta.
$$
This local expression is smooth on the full compactification.
In a frame where $F$ has coefficient $h$, the singular part of
the logarithmic differential is $\partial h/h$. The first input
carries $h$, and the $\partial h$ term from the second input
also wedges to zero against this singular part. The argument
works where **both** components of the divisor vanish.
Likewise the forms used below for integration by parts are
smooth by the same cancellation. Thus all identities obtained
by ordinary differentiation on the complement extend smoothly.
In particular no delta term on a divisor is introduced.

For degrees $p,q$ summing to two the form $J$ is symmetric
with slot sign $(-1)^{(p-1)(q-1)}$. This follows by integrating
$\partial$ by parts. The bubble $W$ is symmetric on degree
one pairs, and zero on degrees $(0,2)$ and $(2,0)$ by the two
successive radial contractions. Define
$$
                  B(\alpha,\beta)=W(\alpha,\beta)
                       +\frac{i}{12\pi^3}J(\alpha,\beta).        \tag{4}
$$
This is a cocycle for the free differential on the shifted open
fields. In fact for $f$ a physical degree-zero input and $\beta$
of degree one, integrate $\bar\partial(\Theta f\wedge\partial\beta)$.
The result is
$$
 J(\bar\partial f,\beta)-J(f,\bar\partial\beta)
   =\int\omega^2 f\wedge\partial\beta
   =-\int\partial f\wedge\beta\wedge\omega^2 .
$$
By (1) the same left side with $B$ in place of $J$ is zero.
The minus sign between terms is the Koszul sign of the first
shifted input, and the other order follows by symmetry.
The scalar differential is inactive here.

## Matching the quadratic gauge sector

Consider two external gauge slots with no scalars or closed fields.
We give the action coefficient convention on repeated inputs.
Restore colors by contraction with
$\operatorname{Tr}_{\rm ad}(\operatorname{ad}a\,\operatorname{ad}b)$
and include the divisor four as in the
[ordered bubble calculation](../../../../notes/reviews/2026-12-14-bubble.md).
Suppress this common multiplier below.

With zero nonnegative data at infinity the degree-zero quadratic
term at length $L$ is
$$
                        W(0,L)-W .                               \tag{5}
$$
Here $W(0,L)$ uses two forward lines of that interval.
To see this, a connected graph with two external gauge slots has
at least one open vertex. At degree zero and two slots, cubic
vertices require one loop and two vertices. The closed flags
force both vertices to be gauge cubics as in the ordered check.
An attached tadpole vanishes by the trace of an adjoint action.
In the two-edge cycle the forward edges must form a forest.
The three contributions are the double backward edge and the
two choices of one backward edge. Expand the bilinear product
with line $P_{0,\infty}-P_{L,\infty}=P_{0,L}$ and omit the
double $P_{0,\infty}$ term. This gives (5) with the same signs.
For rigor first replace zero by $a>0$, then decrease $a$ to
zero in both terms. Every mixed product contains a smooth edge.
The short-time result gives $W(0,L)\to0$ when $L$ decreases
to zero.

The uncut $W$ is nonlocal even on physical fields. In (2) replace
$\partial_{\bar u_j}f$ by an arbitrary smooth one-form component.
The resulting kernel has a nonzero entry at any two distinct
nonorthogonal lines away from the divisors. Choose the corresponding
components times bump functions on disjoint coordinate balls around
such a pair, with constant phases chosen so the real part of this
entry stays positive. Division by $F$ is smooth on these supports.
The pairing is nonzero, whereas every local quadratic density
vanishes on this pair. Thus the boundary condition used in (5)
cannot yield a local limit just by adding a local subtraction at
zero.

Instead add **(4)** at degree zero at infinite time, with the
same color contraction and divisor. The new infinite-time
exponential is still free-closed, so the full positive-length
master equation and scale transport follow as in the combined
solution. A quadratic vertex of degree zero cannot change the
negative degrees. Nor can it contribute to the quadratic answer
in degree zero by any further contraction. Indeed adding a cubic
would increase the external arity of a tree, and making a loop
costs positive degree. In detail, for $v_0$ added vertices and $v_s$ sphere vertices,
$e_c$ closed lines and loop number $\ell$, the degree becomes
$$
             \ell-1+e_c-v_s+v_0\ge\ell-1+v_0 .
$$
The inequality holds with at least one added vertex by identifying
all nonsphere vertices, exactly as in the original count.
Equality at degree zero with such a vertex requires a tree,
$v_0=1$ and $e_c=v_s$. In general the degree bounds both $v_0$
and the loop number. The sum of the vertex valences minus two
per vertex equals the external arity plus $2\ell-2$, bounding
the remaining vertices.
The quadratic result now equals
$$
                      W(0,L)+\frac{i}{12\pi^3}J .
$$
Its limit at zero is the displayed regular local term. In
particular the two terms of (4) cancel on the equal exact tests
(3), which alone could not have detected the nonlocality of (5).
This determines one consistent choice in the quadratic gauge
sector. Other arities and the curved short-time master equation
as a whole still require analysis.

## Cubic variation of the local term

In the scalar-free open Lie algebra the local correction has
zero cubic gauge variation, off shell. This is a separate check
from its free variation in (1). Take a physical matrix-valued
input $\alpha$ of total degree one with graded coefficients,
using the adjoint representation. Thus the Lie part of the
differential on this input is $\alpha^2$ up to a common sign
and coupling. The polarization of $J$ against this variation
is a multiple of
$$
 \int\Theta\wedge\operatorname{Tr}(\alpha^2\partial\alpha)
   =\frac13\int\Theta\wedge\partial\operatorname{Tr}(\alpha^3)=0.
$$
The first equality uses graded cyclicity. In the middle Leibniz
term moving the odd first factor to the end costs a minus sign.
The second equality uses $\partial\Theta=0$ and smoothness of
$\Theta\operatorname{Tr}(\alpha^3)$ over both divisors.
Independent graded coefficients recover each polarization.
This leaves the triangle and higher loop variations to examine.

## Crossed coefficients by a second integration

For integers $k,l\ge1$ use the two functions $(p_0p_1)^k$
and $(p_0p_1)^l$ in the two slots of (3). Let $T(x)$ be their
average product at squared overlap $x$. First choose a unit
vector $Z$ uniformly. The second representative may be taken to be
$\sqrt{x}Z+\sqrt{1-x}\,Y$, where $Y$ is uniform on the unit sphere
orthogonal to $Z$. For each product of $m$ entries of $Y$ with
$m$ conjugates the conditional average is the sum of pairings
of entries $i$ with conjugates $j$, each pair contributing
$\delta_{ij}-Z_i\bar Z_j$, divided by $(m+2)!/2$. Indeed one
can take a standard complex Gaussian in the three-dimensional
orthogonal space. Differentiating its exponential generating
function gives the pairings, and the squared radius has density
$t^2e^{-t}/2$. Unequal numbers give zero by phase.

For $i,j=0,1$ let $n_{ij}$ count such pairs, let $m=\sum n_{ij}$
and let $r$ range through the list of the two row and two column
sums, with repeats. Each such array with all sums at most $l$
contributes to $T(x)$ exactly
$$
 \frac{2(-1)^{n_{01}+n_{10}}\prod_r \binom lr r!}
 {(m+2)!\prod_{ij}n_{ij}!}
 x^{2l-m}(1-x)^m
 \sum_{a=0}^{n_{00}}\sum_{b=0}^{n_{11}}
 (-1)^{a+b}\binom{n_{00}}a\binom{n_{11}}b
 M(k+l-n_{00}+a,k+l-n_{11}+b).
$$
Indeed the cross pairings restore the missing factors of $Z$
and $\bar Z$, while each diagonal pair supplies $1-p_i$.
The factorials enumerate the choices and bijections with those
pair counts. Differentiating the two lines as in the radial
calculation and integrating gives
$$
     W=\frac16\int_0^1(xT')'\,dx=\frac{kl}{3(k+l)}M(k+l,k+l).
$$
The final equality also follows directly from (1).
The [exact calculation](ward_pair.py) compares both evaluations,
interchanges the inputs and checks the independent-line and
coincidence moments for $1\le k\le l\le8$, summing 22,638 arrays
in this order. See the [polynomial coefficients](ward_pair.json)
and a [separate calculation on nonclosed forms](../../../../notes/reviews/2026-12-14-ward.md).
