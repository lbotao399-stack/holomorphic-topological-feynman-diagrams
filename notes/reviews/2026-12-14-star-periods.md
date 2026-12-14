# Independent integration of the 15 terms on core 28

Starting from the [face check](2026-12-14-stars.md), use the
network and normalizations of the [main calculation](../../explore/five-d-cs-costello/order-six/paired-extra/stars.md).
The [replay](2026-12-14-star-periods.py) evaluates each of the
three high-star integrals by Gaussian differentiation and reverses
the order in the final angular integrals. The [receipt](2026-12-14-star-periods.json)
also checks the central star separately.

## Gaussian derivatives

Write $q=15/2$. The three extra links from removing vertex 5
have powers $q-a_i$ opposite the three edges of powers $a_i$,
with two increased by one for the high star. Indeed if $r_i$
are the new links and $\Delta=r_1r_2+r_2r_3+r_3r_1$, the old
powers and the inverse Gaussian determinant give the weight
$$
 \prod_i(\Delta/r_i)^{a_i}
 (\Delta^2/\prod_i r_i)^{-q}
 =\Delta^{\sum a_i-15}\prod_i r_i^{q-a_i}
$$
in logarithmic measures. The logarithmic Jacobian has magnitude
one by homogeneity of $\Delta$. For the central case the successive
eliminations at 5, 4, 1 yield the beta factors
$$
 B(1,3/2)^2 B(1,7/2)^2 B(1,5/2) B(7/2,5/2)
 B(5/2,3)^2 B(5/2,3/2).
$$
The remaining triangle contributes $\Gamma(7/2)/\Gamma(15/2)$,
giving $32\pi^2/657029748375$.

For the high case pin vertices 1 and 3 a unit distance apart.
Integrating the three remaining positions with normalized Gaussian
measure gives the grounded three-row determinant to power $-q$.
The common Schwinger scale has shape $4q-3q=q$ and rate the
ratio of full tree determinant to this minor. Thus the conversion
from position to parameter integrals multiplies by the product
of edge gamma factors divided by $\Gamma(q)$.

For a triangle of powers $a_i$ set $\delta=15-\sum a_i$.
The same change of variables as above and
$\Delta^{-\delta}=(\prod r_i)^{-\delta}(\sum r_i^{-1})^{-\delta}$
leave the Laplace integral of three factors
$$
 B_\nu(d,z)=\int_0^\infty r^{\nu-1}
                       \exp(-d^2r-z^2/r)\,dr,\quad \nu=q-\delta-a_i ,
$$
where $d$ is the opposite distance. The Laplace measure is
$2 z^{2\delta-1}dz/(\Gamma(\delta)\prod_i\Gamma(a_i))$.
The base value is $B_{1/2}=\sqrt\pi e^{-2dz}/d$ by putting
$r=t^2$ and using the sum of the Jacobians under
$t\mapsto z/(dt)$ in the Gaussian with argument $dt-z/t$.
Generate the remaining orders using
$$
 B_{\nu+1}=-\partial_{d^2}B_\nu,\qquad
 B_{\nu-1}=-\partial_{z^2}B_\nu.
$$
After stripping $\sqrt\pi e^{-2dz}$, a term $d^{-m}z^n$ contributes
$(m/2)d^{-m-2}z^n+d^{-m-1}z^{n+1}$ on raising and
$-(n/2)d^{-m}z^{n-2}+d^{1-m}z^{n-1}$ on lowering.
All orders terminate. With distances $A,B,1$ and $A+B=1+2u$
the $z$ integral therefore contributes $2\Gamma(p)/(4(1+u))^p$
for $p=2\delta+\sum n>0$.

## Reversing the integration order

Put $y=1/(1+2u)$ and $x=(2v-1)y$ where $A=u+v$ and $B=u+1-v$.
In these variables each of the 36 final moments is
$$
 2^{a+b+c-26}\int_0^1
 \left(\frac1{(1+x)^a(1-x)^b}+\frac1{(1-x)^a(1+x)^b}\right)
 \int_x^1 y^{a+b+c-27}(y^2-x^2)^6
             (1-y)^6(1+y)^{6-c}\,dy\,dx .
$$
Here $(a,b,c)$ are the denominator exponents on $A,B,1+u$
after taking out $u^6(1+u)^6v^6(1-v)^6$. This accounts for the
Jacobian $1/(4y^3)$. The radial measure and two common links
give the overall factor $4^7/(\sqrt\pi\Gamma(7) AB)$ before
multiplication by the two triangle factors.

The inner rational integral has poles only at $0,-1$. The result
is rational in $x$ times $1,\log x,\log((1+x)/2)$, with rational
coefficients having poles only at $\pm1$. For every summand use the
same upper cutoff $1-\epsilon$ and extract the constant term as
$\epsilon\downarrow0$. The original moments converge individually,
so addition of these constants recovers the integral. At $1$,
for example, for $N\ge1$ the constant in
$\int_0^{1-\epsilon}(1-x)^{-N-1}\log((1+x)/2)\,dx$ equals
$$
 \frac{(1-2^{-N})\log2-2^{-N}/N+
           2^{-N}\sum_{j=1}^{N-1}2^j/j}{N}.
$$
Expand $\log(1-t/2)$ with $t=1-x$, integrating its $N$-th
term separately as a logarithm. With $N=0$ the answer is
$-\pi^2/12+\log^2(2)/2$ by the dilogarithm reflection identity
at $1/2$. At $-1$ the analogous simple denominator $1+x$ gives
$-\log^2(2)/2$ by substitution. The squared logarithms cancel
in each moment and the linear logarithms cancel in each of
the three resulting high-star sums.

The independent calculation gives the three values divided by $\pi^2$
$$
 \frac{391797598}{281584177875}-\frac{293291\pi^2}{2080391040},
 \quad-\frac{1838246708}{2488749046875}
          +\frac{720799\pi^2}{9631440000},
 \quad\frac{996300106}{11732674078125}-\frac{6659\pi^2}{773955000}.
$$

~~~sh
python3 -B 2026-12-14-star-periods.py | cmp - 2026-12-14-star-periods.json
~~~
