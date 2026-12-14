# Check of the all-depth weight bound

The [shifted path argument](../../explore/circuit-general/source-support/weight.md)
passes, with the short-word extension below. I checked the
unit-kernel input requirements against Borinsky and Schnetz,
[Graphical functions in even dimensions](https://arxiv.org/pdf/2105.05015),
especially the proof of Theorem 45, Lemma 97 and Section 25.

## Convolution and endpoints

There is a direct check of the dimension shift at fixed longitudinal
coordinates and transverse radii, before integrating an earlier
graph. Use the notation $a,b,s,R$ of the path proof. For
$|b|<a$ the angular integral of $(a-bu)^{-p}$ in the normalized
$2q$-dimensional measure has its coefficient on $b^{2k}$ equal to
$$
 \frac{2s^{2q-2}}{\pi(q-2)!}\,
 \frac{(p)_{2k}}{(2k)!\,a^{p+2k}}\,
 B(k+1/2,q-1),
$$
where $B$ is Euler's beta function. Odd coefficients vanish.
Take $p=q-1-j$. The multiplier $a$ with exponent $p+1$
multiplies that coefficient by $(p+2k)/p$. In the subtracted
term put $R^2=b^2/(4s^2)$ and use dimension $2q+2$ and
exponent $p+2$. For $k>0$ the relative coefficient is
$$
 \frac{p+1}{2(q-1)}
 \frac{(p+2)_{2k-2}}{(p)_{2k}}
 (2k)(2k-1)\frac{q-1}{k-1/2}=\frac{2k}{p}.
$$
At $k=0$ it is zero. This proves the recurrence on every
noncoincident slice. The omitted set has measure zero.
Multiplication by $\det(L)^r$ in the shifted earlier graph
raises each internal edge power by at most $r$ by the
square-free rooted-forest formula. Consequently every shifted
power is still below the shifted half-dimension. The expansion
is positive, so no cancellations are needed for convergence.

For the unit kernel the local expansion in radial degree $s$
and angular degree $\ell$ gives the two exponents of $z,\bar z$
at least $(s-\ell)/2$. After integration they are at least
$2-q$ by the degree bound. Inversion at infinity multiplies the
inverted result by $|z|^{-2(q-1)}$, giving exponents at most
$-1$. These are precisely the finite and infinite bounds in
Sections 25.1 and 25.2 for $n=q-2$. The factor
$(z-\bar z)^{n+1}$ on the right of the inverse operator in
equation (139) absorbs every innermost power
$(z-\bar z)^{-\ell}$ since $\ell\le n$. Thus its two
single-valued integrations use the given alphabet. The argument
uses that step only on the unit link. It does not apply the
constructible weight theorem directly to a nonunit edge.

## Every word through length $d-3$

Use the [two-forest formula](2026-12-13-support-period.md)
and expand all $j$ marked currents on trees first. A tree tuple
adds the incidence counts $\rho$ of $j$ dual spanning trees
to the scalar powers after the shares are integrated. It
leaves the polynomial $N$ intact. Integrate its three
derivatives by parts on each such input, fixing a rung.
For a differentiated variable $t$ the denominator exponent is
now $q=d+3+j$, and the constant from this term, up to its
specified sign, is
$$
 \frac{\alpha_t+\rho_t-1}{2q}.
$$
The boundary at zero vanishes as $\alpha_t>1$. The one at
infinity vanishes as $\alpha_t+\rho_t\le d+2+j=q-1$.
Each resulting integrand without constants is the corresponding
bare lowered integrand times the $j$ normalized tree weights,
each at most one. The strict subset margins in the bare proof
therefore suffice here too.

The terminal path point has total incident power at least
$3d+4+j-1$, since each of the $j$ trees meets it and at most
one power was lost. This is at least $2q$ for $j\le d-3$.
Thus the terminal elimination costs zero weight uniformly
through this length. Each resulting positive triangle term is
convergent separately. With $d-1$ free points the bound is
$2d-3$.
