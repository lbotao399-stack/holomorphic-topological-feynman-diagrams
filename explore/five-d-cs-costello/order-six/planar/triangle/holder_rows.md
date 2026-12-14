# Real powers in the downset comparison

In the notation of [the row comparison](downset.md), the exponent
doubling can be replaced by **any real power $p\ge1$**, in any
finite number of shares. In particular one can use chamber counts
in the conjugate power $p/(p-1)$ when $p>1$.

Let $n(z)=\max_a\sum_i b_{ai}z_i$ with finitely many rows, all
$b_{ai}\ge0$, and a positive coefficient in every column. The
barycentric case uses $b_{ai}=X_{i,a}/Y_a$. Put
$$
 \Lambda(q)=\int_{z\ge0,\ n(z)\le1}\prod_i d(z_i^{q_i}),\qquad
 L(q)=\frac{\prod_i\Gamma(1+q_i)}{\Gamma(1+\sum_iq_i)},\qquad
 q_i>0.
$$
Then
$$
 \boxed{\displaystyle
       \left(\frac{\Lambda(q)}{L(q)}\right)^p
                   \le\frac{\Lambda(pq)}{L(pq)}.}              \tag{1}
$$
For $p>1$, equality holds exactly when $n$ is linear on the
positive orthant. If the power is between zero and one, the
inequality is reversed.

## Comparison at fixed means

For $t>0$ write $a_i=tq_i$. Integrating the homogeneous sublevel
volumes against $e^{-r}dr$ gives
$$
 Z(t)=\frac{\Lambda(tq)}{L(tq)}
     =\int_{z>0} e^{-n(z)}\prod_i\frac{z_i^{a_i-1}}{\Gamma(a_i)}\,dz .
$$
Let $f$ be the probability density given by the last integrand
divided by $Z(t)$. Both $n(z)\ge c\sum z_i$ for a positive $c$
and $n(z)\le C\sum z_i$ hold. All the positive first moments,
logarithmic moments and differentiations in $t$ below are therefore
justified by exponential bounds at infinity and locally uniform
positive lower bounds on the exponents at each face. Replacing
$n$ by $s n$ multiplies the integral by $s^{-\sum a_i}$, so
$\mathbb E_f n=\sum a_i$.

Compare $f$ with the product density $g=\prod_i g_i$ of independent
gamma laws of shapes $a_i$ and rates
$\lambda_i=a_i/\mathbb E_f z_i$. Thus
$g_i(x)=\lambda_i^{a_i}x^{a_i-1}e^{-\lambda_i x}/\Gamma(a_i)$.
It has the same coordinate means. Its relative entropy comparison is
$$
 0\le\int f\log(f/g)=-\log Z(t)-\sum_i a_i\log\lambda_i.          \tag{2}
$$
Indeed the linear terms in the exponent cancel after averaging.
The inequality follows by integrating $\log(g/f)\le g/f-1$.

We claim for each coordinate
$$
                \mathbb E_f\log z_i\ge\mathbb E_g\log z_i.       \tag{3}
$$
The ratio of the $i$th marginal of $f$ to $g_i$ is log concave.
To see this, remove the common power $z_i^{a_i-1}$. In every other
variable with $a_j<1$ put $z_j=w_j^{1/a_j}$, so
$z_j^{a_j-1}dz_j=dw_j/a_j$. This substitution keeps $n$ convex
because each substituted coordinate is convex and each coefficient
is nonnegative. The remaining powers in the other variables have
nonnegative exponents. Including the factor $e^{\lambda_i z_i}$,
the resulting integrand is log concave jointly.

Here is the integration step explicitly. For one variable $y>0$
to integrate, take any two fixed values of the remaining variables,
giving positive slices $h_0,h_1$ with finite masses $m_0,m_1$.
Let $T$ be the increasing map matching their normalized cumulative
distributions, so $h_1(T(y))T'(y)/m_1=h_0(y)/m_0$.
At the convex combination of the two parameter lists with weights
$1-s,s$, evaluate the new slice at $(1-s)y+sT(y)$. Its value is
at least $h_0(y)^{1-s}h_1(T(y))^s$, and the Jacobian is
$1-s+sT'(y)\ge T'(y)^s$. Thus its integral is at least
$m_0^{1-s}m_1^s$. This proves log concavity after one integration
and iterates. The slices used here are continuous on the open
orthant and integrable in the eliminated variables by the same
exponential bounds.

The two marginal densities have equal mass and equal mean. Unless
identical, their difference is positive on an interval and negative
on both sides up to possible equalities, by log concavity of their
ratio. A single sign change is excluded by integrating the difference
against the coordinate minus the crossing point. Subtract from
$\log x$ its secant through the endpoints of that interval. This
leaves a nonnegative function inside and a nonpositive one outside,
proving (3).

## The power comparison

Use $\psi=(\log\Gamma)'$, so
$\mathbb E_g\log z_i=\psi(a_i)-\log\lambda_i$ by direct
differentiation of the gamma integral. From (2) and (3),
$$
 \begin{aligned}
 t^2\frac{d}{dt}\left(\frac{\log Z(t)}t\right)
 &=\sum_i a_i\big(\mathbb E_f\log z_i-\psi(a_i)\big)-\log Z(t)\\
 &\ge-\sum_i a_i\log\lambda_i-\log Z(t)=\int f\log(f/g)\ge0.
 \end{aligned}
$$
Comparison at $t=1,p$ proves (1). If the integral in (2) vanishes,
$f=g$ almost everywhere. Comparing the continuous positive
densities and using homogeneity then shows $n(z)=\sum\lambda_i z_i$
throughout the orthant. For a linear gauge direct scaling gives
$Z(t)=\prod\lambda_i^{-tq_i}$, proving the equality statement.

## Directed threshold integrals

In [the many-row formula](downset.md#integrating-many-rows), let
$q_i$ now mean the full list of exponents at vertex $i$.
Write $d_i=\sum_j q_{ij}$. For independent uniform positions the
pointwise bound and the row change of variables give
$$
 \mathbb E\prod_i\Lambda_i(q_i)^p
 \le\left(\prod_i L(q_i)^p
            \frac{2}{(1+p d_i)(2+p d_i)}\right)
         \mathbb E_{\rm rows}\det(I-P)^{-2}.                    \tag{4}
$$
The Dirichlet rows on the right have parameters $p q_{ij}$
and slack three. Indeed the factors involving gamma functions
of the separate doubled or rescaled exponents cancel. Formula (4)
does not require equal numbers of targets. To use a maximum
of the share monomial instead of a row integral, the direct box
bound on its $p$th power also works. In this case one may replace
$L(q_i)^p$ by the smaller $L(pq_i)$ for that row, by (1) on a
rectangular gauge with unit sides.

## Rational controls

Split the variables into two blocks of exponent sums $a,b$ and
write $u,v$ for their coordinate sums. Test the gauges
$\max(u,v,(xu+yv)/z)$ for four positive integer pairs $x,y$
and positive half-integers $z$. The normalized integral depends
only on the exponent sums, since the simplex integrations inside
each block cancel in the normalization. Thus these tests apply for
arbitrarily many variables, including arbitrarily small exponents.
At integer $a,b$ the answer is
$$
  \binom{a+b}a
  \int_0^{\min(1,z/x)}
          a u^{a-1}\min(1,(z-xu)/y)^b\,du .
$$
The [checker](holder_rows.py) uses polynomial integrals in both
block orders with $a,b$ multiples of three. For each tested rational
$p$, $pa,pb$ are integers, so clearing the common exponent
denominator makes the comparison rational. Only $z\le\min(x,y)$
leaves a linear gauge. The [receipt](holder_rows.json) has
900 strict inequalities and 500 equalities.

~~~sh
python3 -B holder_rows.py | cmp - holder_rows.json
~~~
