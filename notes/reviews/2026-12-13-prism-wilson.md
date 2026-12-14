# Two reversed Wilson prism integrals

The [graph 5 calculation](../../explore/line-defects/4d-cs-crossing/chambers/prism/README.md)
uses positive Schwinger coordinates before continuation. I obtained
the same four coefficient vectors starting at the two resistance
numerators. The [independent replay](2026-12-13-prism-wilson.py)
uses 100 reversed and exchanged radial solves from the
[adjacent-square check](2026-12-13-square-adjacent.md) and 196
divisions in the star variable. After ordinary polynomial division
by $L^n$, solve for the remainder in the basis $1,L,\ldots,L^{n-1}$
and integrate the resulting powers of the affine polynomial. This
gives exactly the rational and logarithmic columns, including both
arctangent coefficients.

For the Jacobians, $S=L^2/(rst)$ contributes exponent $-m-3$
from the determinants. The absolute star Jacobian is $L^3/(rst)^2$.
Multiplication by the three star powers gives $2m+3-g-h-i$
in the denominator and the stated exponents in $r,s,t$.
Rescaling $a,b$ by $D^2/C$ gives the measure and powers
$(D^2/C)^{2+\alpha+\beta}$, with linear coefficients
$(B+C)/C,(A+C)/C$ and product $1+(D/C)^2$.
At fixed $d$ the derivative of $E$ is
$2E/(\lambda(1+\lambda^2))$. At fixed $d,E$ the absolute
derivative of $\xi$ is $2D^2/(d(E+F)y)$. These and $4x^3$
give the Jacobian in (5).

For the upper arc put $\phi=\arg\lambda$ and
$\delta=\arg(1+\lambda^2)$. Since $|\lambda|\le1$,
$0\le\delta\le\phi\le\arctan(1/4)$.
The arguments of $E,F,\xi,C$ are exactly
$2\phi-\delta,-\delta,2\phi-2\delta,2\phi-2\delta$.
Thus the two possible products in $L$ involving $s$ and the
one involving $rt$ have positive real part. The same holds
for every term of (2). The vanishing order at zero is
$3+4+2(2m+2-h-i-n+e+\gamma)=5+2(g+e+\gamma)$.
This proves the arc comparison even before the elementary
integrations. The negative $s/F$ letters coalesce on the same
ray. Starting at $y=1$ removes all finite non-endpoint
$t/\xi$ letters there. At the next endpoint the inner $y$ scale
has imaginary letters and the outer one has real letters.
Differentiating those lists separately avoids artificial differences.
At $x=0$ the positive $\lambda=x$ letter is off the upper ray
on scale $x$. The fourth-root factors with exponent differences
$1,2,3$ give orders dividing $4,8,12$ respectively. At difference
four only signs occur, giving order dividing eight. These checks
confirm the level 24 and weight seven upper bounds.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-prism-wilson.py | cmp - 2026-12-13-prism-wilson.json
~~~
