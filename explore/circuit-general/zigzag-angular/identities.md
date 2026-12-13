# A Poisson proof of the two-loop triangle spectra

The [checker](identities.py) tests all positive integer powers in the
convergence region through dimension 14. It takes the coefficient lists
from [spectral.py](spectral.py) and uses the independently normalized
[one-loop triangles](../three-stars/star.py). The Poisson and growth
tests below suffice to prove the two-loop answers without using the
Mellin residue calculation. The [receipt](identities.json) also records
extra algebraic tests.

| Dimension | Convergent tuples | Spectra | Raised edges | Contracted edges |
|---:|---:|---:|---:|---:|
| 4 | 1 | 1 | 0 | 1 |
| 6 | 20 | 16 | 8 | 12 |
| 8 | 136 | 91 | 79 | 57 |
| 10 | 550 | 326 | 374 | 176 |
| 12 | 1,646 | 897 | 1,221 | 425 |
| 14 | 4,052 | 2,079 | 3,176 | 876 |

Run `python -B identities.py` in this directory. All equalities use
rational polynomial arithmetic, including the endpoint tests.

## Integral and Poisson equation

In dimension $2q$, take a unit vector $p$ and a second external point
$z$ distinct from $0,p$. Write the integral in the edge order used by
the checker,

$$
F_q(a,b,c,d,e)=\int
\frac{d^{2q}u\,d^{2q}v}{\pi^{2q}
 |u-p|^{2a}|u|^{2b}|u-v|^{2c}|v|^{2d}|v-z|^{2e}} .
$$

The path powers in `spec` are $a,c,e$, followed by the two radial
powers $b,d$. Besides $1\le a,b,c,d,e<q$, the strict conditions are

$$
 a+b+c>q,\quad c+d+e>q,\quad b+c+d<2q,\quad a+b+c+d+e>2q.
$$

They follow respectively from taking either variable to infinity, both
to zero, and both to infinity. The estimates below also show sufficiency.

Let $J_q(b,a,c)$ be the one-loop integral in $u$ after setting $v=z$,
with measure $d^{2q}u/\pi^q$. Differentiating the last edge gives

$$
\frac14\Delta_z F_q =
\begin{cases}
e(e+1-q)F_q(a,b,c,d,e+1),&e<q-1,\\[2mm]
-\dfrac{|z|^{-2d}}{\Gamma(q-1)}J_q(b,a,c),&e=q-1.
\end{cases}
$$

The second line is the flux of the fundamental solution
$|z-v|^{2-2q}$ through a small sphere, divided by $4\pi^q$.
The first line has no contact term because the flux tends to zero.
These distributional identities apply locally away from $0,p$.
Increasing $e$ up to $q-1$ preserves the four strict inequalities.

Put $t=z\cdot p$, $\rho=|z-tp|$, $X=t+i\rho$, $Y=t-i\rho$ and

$$
A=XY,\quad B=(1-X)(1-Y),\quad W=X-Y,\quad L=\log A .
$$

For an axially invariant function,

$$
\frac14\Delta_z
=\partial_X\partial_Y-\frac{q-1}{W}(\partial_X-\partial_Y).
$$

In the candidate formula the coefficient polynomials $p_j(X,Y,L)$
are the output of `spectral`, and $g_q(k)=\Gamma(q-k)/\Gamma(k)$.
The candidate is

$$
g_q(a)g_q(c)g_q(e)\,
\frac{p_0+B^{q-1}\sum_{n=1}^{5}p_n S_n}
{A^{q-2}B^{q-1} W^{2q-3}},\qquad
S_n=\operatorname{Li}_n(X)
-\sum_{j=1}^n\frac{(-1)^j L^{n-j}}{(n-j)!}\operatorname{Li}_j(Y).
$$

Here $\operatorname{Li}_n(X)=\sum_{r\ge1}X^r/r^n$ in the unit disk.
The derivatives for the check are

$$
S_1=-\log B,\qquad
\partial_X S_n=S_{n-1}/X\quad(n>1),\qquad
\partial_Y S_n=\frac{L^{n-1}}{(n-1)!(1-Y)}.
$$

The one-loop triangle variable is $(2S_2-LS_1)/W$. The checker
multiplies each differentiated expression by the common denominator
and one extra $ABW$ per derivative, then compares all six coefficients.
No linear independence of the words is needed.

## Boundary conditions and uniqueness

The argument works by descending $e$ at fixed $a,b,c,d$. At each step
the difference between the candidate and the integral is harmonic off
the axis, by the Poisson equations and the preceding step. Three issues
remain, the real axis, the points $0,p$ and infinity.

### The axis

The displayed $S_n$ are single-valued and real analytic away from the
two marked points. One can see this inductively from their differentials.
The local series near zero is single-valued. Near 1 the differential for
$n>1$ has size bounded by a constant times $1+|\log|1-X||$, using the
previous word and $L=O(|1-X|)$, so its small circle integral tends to
zero. The two puncture periods thus vanish. The differentials are closed
by the derivative formulas. This also bounds the words at 1 by logarithms.

The checker verifies $p_0(Y,X,L)=-p_0(X,Y,L)$ and

$$
p_i(Y,X,L)=(-1)^i\sum_{j=i}^{5}
       \frac{L^{j-i}}{(j-i)!}p_j(X,Y,L).
$$

Consequently the numerator is antisymmetric under $X\leftrightarrow Y$.
It vanishes at $\rho=0$ away from $0,p$. This excludes the leading
possible pole $\rho^{-(2q-3)}$. The integral itself is smooth near
such axis points by local elliptic regularity, starting from the smooth
one-loop source in the contracted equation. The latter is smooth there
by splitting its integral near the separated singularities and translating
the integration variable near the moving one.

To exclude every remaining negative power, apply
$\partial_t^2+\partial_\rho^2+(2q-2)\rho^{-1}\partial_\rho$
to the difference. A lowest negative power $\rho^k$ would have
$k(k+2q-3)=0$, impossible after the preceding cancellation.
The candidate has a convergent Laurent expansion since the numerator
is analytic there. The resulting regular expansion is even in $\rho$,
so the axis is removable in the full space.

### Endpoint tests for the candidate

Write $r$ for distance to the endpoint being tested, and take total
degree in $X,Y$ treating logarithms separately. The checker establishes
the following orders for the entire numerator before division.

| Endpoint | Denominator order in $r$ | Numerator test |
|---|---:|---|
| $0$ | $4q-7$ | all degrees $\le 2q-5$ vanish |
| $1$ | $4q-5$ | all degrees $\le 2q-3$ vanish |
| Infinity | $6q-9$ | all Laurent degrees $\ge 6q-9$ vanish |

At 0, substitute the defining polylogarithm series. At 1 the word part
already contains $B^{q-1}$. In $p_0$ substitute $X=1-u,Y=1-v$ and
$L=-\sum_{j\ge1}(u^j+v^j)/j$. At infinity the checker uses

$$
S_n(X,Y)=(-1)^{n+1}S_n(1/X,1/Y)-L^n/n!.
$$

This follows by differentiating both sides with the displayed rules and
matching at $X=Y=-1$. The identity reduces the test at infinity to a
finite Laurent calculation. Only powers that can reach a listed threshold
are retained in these endpoint tests. The code compares the full
polynomials for the Poisson identities.

The table separates the radial order from the angular factor in $W$.
Uniformity up to the axis follows as well. Around either finite point
write $X-X_0=r e^{i\theta}$ and at infinity use $X=r e^{i\theta}$.
The bounds for the numerator persist under any fixed number of angular
derivatives, by convergent series near 0 and infinity, and by the
word derivatives near 1. The axis argument gives a zero of order at
least $2q-3$ in $\theta$ at 0 and $\pi$. Taylor's theorem there gives
the additional factor $|\sin\theta|^{2q-3}$ needed to cancel the angular
denominator. Hence the candidate is $o(r^{2-2q})$ near each marked point
and tends to zero at infinity.

### Bounds for the integral

For the one-loop source as a function of $v$, splitting into balls of
radius half the separation from the nearby fixed singularity and the
remaining annuli yields the bounds

$$
J_q(b,a,c)(v) =
\begin{cases}
 O\!\left(r^{-2\max(0,b+c-q)}(1+|\log r|)\right)&v\to0,\\
 O\!\left(r^{-2\max(0,a+c-q)}(1+|\log r|)\right)&v\to p,\\
 O\!\left(r^{-2\min(c,a+b+c-q)}(1+\log r)\right)&|v|\to\infty .
\end{cases}
$$

Indeed, near 0 the two balls give the power $2q-2b-2c$ by scaling,
and the remaining local radial integral is bounded by a constant times
$\int_r^1 s^{2q-1-2b-2c}ds$. Near $p$ exchange $a,b$. At infinity
the ball $|u|<r/2$ gives the factor $r^{-2c}$ times a bounded part
and $\int_2^{r/2}s^{2q-1-2a-2b}ds$. The remaining region scales
with power $2q-2a-2b-2c$.

Multiplying by $|v|^{-2d}$ gives a local exponent $m$ strictly below
$q$ at either fixed point by the convergence conditions. The final
convolution against $|v-z|^{-2e}$ obeys the same ball and annulus
estimate, now bounded locally by a constant times
$r^{-2\max(0,m+e-q)}(1+|\log r|)^2$. At infinity put
$h=d+\min(c,a+b+c-q)$. Then $h+e>q$ and the convolution decays at
least as $r^{-2\min(e,h+e-q)}(1+\log r)^2$.

Both functions therefore have growth strictly below the fundamental
solution at the marked points. The isolated singularities of their
harmonic difference are removable. Decay at infinity forces that
difference to be zero. This completes the descending argument for
every tested tuple. The argument applies to any even dimension once the
stated polynomial and endpoint identities have been verified there.

## Additional integral identities

These tests use the same rational word arithmetic. They check changes
of dimension, exponents and external normalization independently of the
Poisson recursion.

**Inversion.** Inverting both integration points about 0 sends the radial
powers to $b'=2q-a-b-c$ and $d'=2q-c-d-e$. Reversing the path and
rescaling by the new endpoint length gives

$$
F_q(a,b,c,d,e)=
 A^{a+b'+c+d'+e-2q-e} F_q(e,d',c,b',a).
$$

The checker uses positive $b',d'$ for this test and the following split.

**Splitting the internal edge.** Put $h=a+b+c-q$. The transformation is

$$
F_q(a,b,c,d,e)
=\frac{g_q(a)g_q(b)g_q(c)}{g_q(h)} F_q(q-b,q-a,h,d,e).
$$

For $a+b>q$, split the internal propagator by the normalized integral
of two propagators with powers $2q-a-b$ and $h$. Their convolution
coefficient is $g_q(2q-a-b)g_q(h)/g_q(c)$.
The original left vertex now has total power $2q$, so inversion at
one neighbor reduces its integral to the two-propagator beta integral.
This gives the three opposite powers $q-a,q-b,a+b-q$ with coefficient
$g_q(a)g_q(b)g_q(2q-a-b)$. The fixed edge has unit length.
For $a+b<q$ apply the reverse move, and equality is immediate at
$a+b=q$. On the right side the fixed edge contributes the additional
factor $A^{q-d-e}$.

**Radial derivative.** Integrating the divergence of the original
integrand times $u$ gives

$$
\begin{aligned}
0={}&(2q-a-2b-c)F_q(a,b,c,d,e)\\
&-aF_q(a+1,b-1,c,d,e)+aF_q(a+1,b,c,d,e)\\
&-cF_q(a,b-1,c+1,d,e)+cF_q(a,b,c+1,d-1,e).
\end{aligned}
$$

This uses $2u\cdot(u-v)=|u|^2+|u-v|^2-|v|^2$. The analog at $v$
has $A$ multiplying the raised endpoint term. Only absolutely
convergent rows enter the test, including cases with a missing radial
edge evaluated by the elementary convolution. A smooth cutoff at each
singularity and at infinity justifies the divergence identity. For
the moving edge, the derivative of the cutoff costs one inverse
distance, controlled by the strict raised-power inequalities.

**Dimension.** Write $r_a,\ldots,r_e$ for the five Gaussian parameters.
Integration in $u,v$ gives the determinant

$$
D=(r_a+r_b)(r_d+r_e)+r_c(r_a+r_b+r_d+r_e)
$$

to power $-q$. The exponent is minus the sum of squared external
distances times the following three polynomials divided by $D$,

$$
\begin{array}{c|l}
 |p-z|^2 &r_a r_c r_e\\
 |p|^2 & r_a\big[r_b(r_c+r_d+r_e)+r_c r_d\big]\\
 |z|^2 & r_e\big[r_d(r_a+r_b+r_c)+r_b r_c\big].
\end{array}
$$

Thus each negative squared-distance derivative increases $q$ by one
and inserts the corresponding polynomial. The unchanged function is
the same dimension shift with insertion $D$. Each factor $r_j$ raises
the corresponding power by one and multiplies by its old value. The
derivative in $|p|^2$ at unit length follows by homogeneity with degree
$2q-a-b-c-d-e$ in the three squared distances. These give four
comparisons for each convergent tuple in the preceding dimension.
