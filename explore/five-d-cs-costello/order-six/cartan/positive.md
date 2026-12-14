# Rigorous values of the two common adjacent moments

Use the normalized [physical control on marked core one](periods5.md).
Let $I_0,I_1$ be the two integrals in the box following
[equation (5)](periods.md#coefficients-of-the-outer-angles),
in order. The following are strict rational bounds.

| Moment | Lower bound for $10^{32} I_j$ | Upper bound for $10^{32} I_j$ |
|---|---:|---:|
| $I_0$ | 301968091300593869048888445164445 | 301968091300593869048888445164446 |
| $I_1$ | 6860180148688401831430126125725 | 6860180148688401831430126125726 |

The [signed calculation](lift.md) uses these enclosures with
exact rational coefficients. The proof here does not use numerical
agreement between two quadratures as an error estimate.

## Compact integration domains

In [the pencil basis](periods5.json) divide by 894 as before.
Write $a=1293/149$ and
$$
 u=1047/298,\quad v=864/149,\quad w=333/149 .
$$
Then $A=x+y+u+v+w$, $B_1=xy+v x+u y+19872/894$ and
$C=(292032+58944x+39996y+7684xy)/894$.
Since $p_1=S/(y+c)$ and $B_1=(y+c)(x+b_1)$, one has
$$
 I_j=\int_0^\infty\int_0^\infty
 \frac{\arctan(B_1/\sqrt{AC})}{\sqrt A\,B_1(y+a)^j}\,dx\,dy.
$$
Take $x=u(s^{-2}-1)$ and $y=v(t^{-2}-1)$ on the unit square.
Split it by the diagonal and use $(s,t)=(rq,r)$ and $(r,rq)$,
each for $0<r,q<1$. On either square put
$$
 A_*=\frac{s^2t^2 A}{r^2},\qquad
 B_*=s^2t^2 B_1,\qquad C_*=s^2t^2 C,\qquad Y_*=t^2(y+a).
$$
These are polynomials with nonnegative coefficients and strictly
positive constant terms. In particular $B_*=uv+(19872/894-uv)s^2t^2$.
The diagonal split has absolute Jacobian $r$, canceling the last
corner singularity. The two integrands with measure $dr\,dq$ are
$$
 \frac{4uv}{\sqrt{A_*}\,B_*}
 \left(\frac{\pi}{2}-\arctan Z\right)
 \left(\frac{t^2}{Y_*}\right)^j,\qquad
 Z=r\frac{\sqrt{A_*}\sqrt{C_*}}{B_*}.
$$

## Uniform analytic bound

Divide each axis into 14 equal intervals. Fix one variable in its
real interval and take the other on a complex disk of radius $1/10$
about its interval centre. Each of the four polynomials changes
by less than $1/5$ of its value at this centre. Indeed if $c$ is
the centre of the active variable and $l,h$ the ends of the fixed
variable's interval, the relative change of a polynomial $F$ is
bounded by
$$
 \frac{F(c+1/10,h)-F(c,h)}{F(c,l)}
$$
by the nonnegative Taylor coefficients. The [rational scan](positive.py)
checks both active-variable choices on both squares and gives a
maximum $201453504/1213729775<1/5$.

Let $Z_0$ be the real centre value. The real quotient
$\sqrt{A_*}\sqrt{C_*}/B_*$ is bounded by $16/5$ using the
endpoint maxima for the numerator and $uv$ for the denominator.
Its modulus on the disk grows by at most a factor $3/2$.
Each square root changes relatively by at most $1/9$, by
rationalizing its difference and using $\sqrt{4/5}>8/9$.
Thus the quotient changes relatively by at most
$((10/9)^2-1+1/5)/(4/5)<11/20$. Including the possible change
in the prefactor $r$ gives
$$
 |Z-Z_0|\le(11/20)Z_0+12/25
 <(3/4)\sqrt{1+Z_0^2}
$$
by the squared norm of the two coefficients.
Both logarithms $\log(1\pm\mathrm i Z)$ continue analytically
from the centre. Their magnitudes are less than five since
the centre logarithm has magnitude at most $\log4+\pi/2$ and
the added power series is bounded by $\log4$.
Thus the angle has magnitude less than seven. Also
$|\sqrt{A_*}|>1$, $|B_*|>16$, $|Y_*|>4$, $|t|^2<2$ and
$4uv<84$. Both integrands are bounded by 40 on every such disk.

## Error and exact rounding

Use the 42-point Gauss–Legendre rule on each real subinterval.
Its exactness through degree 83 follows by polynomial division
by the orthogonal polynomial of degree 42. The weights are
positive since each is the integral of the square of the
corresponding cardinal polynomial of degree 41. On the real
interval the Taylor tail past degree 83 is bounded by
$$
 40(5/14)^{84}/(1-5/14)
$$
using the ratio of half width to radius and Cauchy's estimate.
Both integration and the positive rule have norm one on the
whole axis, so replacing one axis costs at most twice this
bound. Replace the two axes in turn, then add both squares.
The total error is bounded by eight times the displayed tail.

The [replay](positive.py) uses 220-bit real balls for the nodes,
weights and values, expands the resulting intervals by this
error and checks strict inclusion in the stated rational bounds.
The [receipt](positive.json) includes the full rational error.

~~~sh
python3 -B positive.py | cmp - positive.json
~~~
