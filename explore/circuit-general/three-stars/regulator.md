# Three full five-loop kernels from two Euler identities

At the original fixed sources the coefficient vectors, in the column
order shown, are

| Historical graph | $1$ | $\zeta(3)$ | $\zeta(5)$ | $\zeta(3)^2$ |
|---:|---:|---:|---:|---:|
| 57 | $273948513593/15676416000$ | $191150233/2551500$ | $-2382973/22680$ | $-85817/31500$ |
| 61 | $233527528069/653184000$ | $1508731507/1512000$ | $-22739231/15120$ | $11647/5250$ |
| 65 | $374256537211/40824000$ | $3734381783/94500$ | $-245074006/4725$ | $-1061201/525$ |

The inputs are the original scalar archives for [57 and 61](original_57_61.md)
and [65](../missing-core-scalar-20261209/README.md). The
[triangle calculation](triangles.md) combines the products at fixed $z$
before the last integration. Here we integrate its full sum. The
[receipt](regulator.json) retains a linear identity for every pole and
constant coefficient on each graph. There are no fitted real constants.

## One common analytic family

Write $x=|z|^2$, $y=|1-z|^2$ and $D=4xy-(1-x-y)^2=-\Delta$. Use the
upper half-plane coordinate $z=t+\mathrm i r$, where $r$ is the
nonnegative radius transverse to the fixed hub axis. Thus
$D=4r^2$ and $dx\,dy=4r\,dt\,dr$. After integrating the transverse sphere,

$$
\frac{d^{2q}z}{\pi^q}
\longmapsto \frac{(q-1)!}{(2q-2)!}
    D^{q-3/2}\,\frac{dx\,dy}{\pi},\qquad x,y>0,\quad D>0.
$$

The four-dimensional unit triangle $T$ is as in [the input](triangles.md).
For integer level $W$, take the following moments with common complex
regulator $s$,

$$
 H_k(m,n;W)=\int_{D>0,\ x,y>0}
 x^m y^n D^{W-1/2+s}T^k\,\frac{dx\,dy}{\pi}.
$$

A row $[m,n,d,k,i,j,c]$ of the combined input contributes

$$
 c(-1)^d\frac{(q-1)!}{(2q-2)!}\,
 \partial_m^i\partial_n^j H_k(m,n;q-1+d).
$$

Here each parameter derivative inserts the corresponding real logarithm.
The only degrees needed satisfy $k+i+j\le3$.

### Continuation and boundaries

To justify simultaneous manipulations, first add auxiliary complex shifts
$u,v$ to every $m,n$, then use a common multiplier $x^u y^v D^s$ on
the entire finite sum. One common domain of absolute convergence for
any finite collection of these moments and shifts has $\Re s$ sufficiently
large and $\Re u,\Re v$ near $-3\Re s/4$. Near zero in
$z=\rho e^{\mathrm i\theta}$ the radial measure and powers are

$$
 \rho^{2(m+u+W+s)+1}\,d\rho\,
 \sin^{2(W+s)}\theta\,d\theta
$$

up to constants, the analytic $y^{n+v}$, the triangle factors and
logarithms. Near one the roles of $x,y$ exchange. At infinity use
$z\mapsto1/z$ and reflection, with $x'=1/x$, $y'=y/x$,
$D'=D/x^2$ and $T(x',y')=x T(x,y)$. The Jacobian on $x,y$ is $x^{-3}$.
Thus the same zero test applies with the first exponent replaced by
$-(m+u)-(n+v)-2W-2-2s+k$. These estimates also give vanishing
boundary terms for the differentiations below in the common domain.

For continuation, on compact parts of the real axis away from $0,1$,
$T$ is real analytic in $t,r^2$. Indeed its numerator is real analytic
and odd under conjugation and the denominator is $2\mathrm i r$.
Near zero it has an expansion as real analytic coefficients times
$1,\log x$. This follows by dividing the differences of dilogarithms
and of $\log(1-z)$ by $z-\bar z$ in the convergent series there.
Reflection and inversion give the other two expansions. At an angular
endpoint one can use $\sin\theta$ as local variable. Taylor subtraction
in the radial and angular variables therefore continues the integral
meromorphically, by integration of monomials times powers of logarithms.
For any specified bounded region of the parameters sufficiently many
subtractions give an absolutely convergent remainder there. In particular
the possible pole equations at the three ends and at the angular
boundaries each have a nonzero coefficient of $s$. Restriction to
$u=v=0$ is a well-defined meromorphic family in $s$.

The original sum represents products of convergent stars at $q=7$.
Before expansion there is no angular pole, even on the real axis away
from the three ends. Near each end the same Taylor and logarithm
expansions apply, with finitely many negative powers from rational
coefficients. The individual stars are regular through the real axis
there for nonzero distance to the end. Equivalently, after clearing
the finite powers of $x,y$, the apparent factors $r^{-2a}$ cancel:
each of the Taylor coefficients of $r^{2h}$ in the numerator for
$h<a$ vanishes on an open interval of the real axis. Near zero this
coefficient is an analytic Laurent series in $t$ with polynomial
dependence on $\log(t^2)$, so all its logarithmic coefficients vanish
separately. The same argument applies at the other ends.
Absolute convergence of each original scalar integral then forces the
first nonzero radial exponent, including the radial measure, to exceed
$-1$. A nonintegrable leading log polynomial would diverge on an open
interval of angles. Thus the original combined integral is holomorphic
near $u=v=s=0$. Its continued expression agrees there by uniqueness,
since the common domain and this neighbourhood are in the domain of
convergence of the unsplit products, which is convex in real shifts by
Hölder's inequality. This also applies to the reference periods below.

## Two Euler equations

Consider the two vector fields

$$
 V_x=2x\partial_x+(x+y-1)\partial_y,\qquad
 V_y=(x+y-1)\partial_x+2y\partial_y .
$$

Each has divergence three and sends $D$ to $2D$. The two derivatives of
$T$ from the triangle calculation give

$$
 V_x T=-T-\frac{\log x}{y},\qquad
 V_y T=-T-\frac{\log y}{x}.
$$

Put $M=m+1$, $N=n+1$ and $w=W+s-k/2$. In the next formulas unshifted
moments have arguments $(m,n;W)$ and subscripts $x,y$ after a comma
raise $m,n$ respectively by one. Integrate the divergence of $V_x$
times the integrand of $H_{k,y}$, and likewise $V_y$ times the
integrand of $H_{k,x}$. Meromorphic continuation gives

$$
\begin{aligned}
 N H_{k,x}+(2M+N+2w)H_{k,y}
 &= N H_k+k\partial_m H_{k-1},\\
 (M+2N+2w)H_{k,x}+M H_{k,y}
 &= M H_k+k\partial_n H_{k-1}.
\end{aligned}
$$

For $k=0$ drop the lower moments. Eliminating $H_{k,y}$ gives

$$
\begin{aligned}
 &(M+N+w)(M+N+2w) H_{k,x}\\
 &\quad = M(M+w)H_k+
 \frac{k}{2}\big[(2M+N+2w)\partial_n-M\partial_m\big]H_{k-1}.
\end{aligned}
$$

The [implementation](regulator.py) differentiates this identity in
$m,n$ by the full product rule. It reduces each positive $M$ by solving
the forward shift equation at $M-1$, and increases each negative $M$ by
solving the reverse equation at $M$. The other index uses reflection.
Every pivot is nonzero over $\mathbb Q(s)$. At fixed distance
$|M|+|N|$ newly generated terms lower $k$ or, at equal $k$, lower
$i+j$. This reduces every integral to $m=n=-1$.

To change $W$ by one, insert
$D=-1+2x+2y-x^2-y^2+2xy$ and reduce back to $(-1,-1)$.
The resulting matrix is triangular in the same order on the twenty
triples $(k,i,j)$. The code checks the rational pivots used in its
inverse and returns all moments to $W=1$. It then uses reflection to
exchange $i,j$ if needed. All reductions to this point use complete
rational functions of $s$.

## A finite system for the required coefficients

For the rest of the proof let $H_{kij}$ denote
$\partial_m^i\partial_n^j H_k(-1,-1;1)$, with differentiation before
specialization. At these arguments the integral is regular near $s=0$
for every $k\ge1$. At $k=0$ the only possible divergence is at infinity,
and the log degree bounds the pole order by $i+j+1$. These bounds
follow from the radial tests above. They determine exactly how far to
expand each rational multiplier when extracting nonpositive powers of
$s$. For example the multiplier of $H_{012}$ is needed through $s^4$
inclusive. No higher coefficient can contribute.

One rational equation follows from the elementary two-point integral.
For $a=2+s$, integrating the two Schwinger exponentials against
$D^{a-3/2}dx\,dy/\pi$ gives

$$
 H_0(m,n;1)=
 \frac{4^{a-1}\Gamma(a-1/2)}{\sqrt\pi}\,
 \frac{\Gamma(a+m)\Gamma(a+n)\Gamma(-m-n-a)}
 {\Gamma(-m)\Gamma(-n)\Gamma(2a+m+n)} .
$$

Indeed for exponential parameters $b,c>0$, the integrations in $t,r$
give the prefactor on the right times
$(b+c)^{-a}\exp[-bc/(b+c)]$. Integration in the sum and ratio of $b,c$
then gives the three gamma factors and the beta denominator.
Duplication and reflection give

$$
 H_{000}=-2\pi/\sin(\pi s),\qquad
 \frac{H_{001}}{H_{000}}
 =-\pi\cot(\pi s)+\psi(1)-\psi(2+2s),
$$

where $\psi$ is the logarithmic derivative of $\Gamma$.
The coefficients of the ratio from $s^{-1}$ through $s^2$ are
$-1,-1,2,4\zeta(3)-4$, using the convergent Taylor series of $\psi$
at one. In particular the one equation labelled "gamma" is

$$
 [s^1]H_{001}+[s^2]H_{000}+[s^1]H_{000}-2[s^0]H_{000}
 =8-8\zeta(3).
$$

For each of the eighteen [level-three periods](../fiveloop/tables/K33+e_q3.json)
we use its known constant coefficient and the vanishing of every pole.
The earlier [four-loop reduction](../missing-core-scalar-20261209/nonplanar_verification.json)
verified these same reference values independently. The resulting
system including the gamma equation has rational rank 25. No uniqueness
claim for all the moment coefficients is needed. The calculation gives
a linear combination of the actual input equations for each of the
five Laurent powers $-4,-3,-2,-1,0$ of each requested kernel. In the
[certificate](regulator.json) a label "q3.r.h" denotes power $h$ of
the reference at zero-based index $r$. The [replay](regulator_check.py)
multiplies every combination back against the original coefficient rows.
It checks zero at all four negative powers and gives the table above at
power zero, without using any arithmetic independence of zeta values.

## Checks and reproduction

With Python and python-flint, from this directory run

~~~sh
python -B original_57_61.py --output /tmp
python -B regulator_check.py --directory /tmp
python -B regulator_check.py --controls
~~~

The first command regenerates the missing original archives with the
[reconstruction dependencies](original_57_61.md). The second runs all
three evaluations, including the original input and summed triangle
hashes. The last is a separate [scalar control](regulator_controls.json)
that omits all three historical kernels. It uses the same level-three
calibration to recover $36\zeta(3)^2$ at unit powers in level two and
each of the 429 level-four reference values. No level-four value enters
the calibration.
