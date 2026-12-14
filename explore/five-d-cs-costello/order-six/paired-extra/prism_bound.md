# Signs for the full degree-28 face of core 59

With the [same face and rank normalization](prism_lower.md), now
include all 208 monomials. Write its total as
$N^2(A_2+N^2A_4+N^4A_6)$. All three coefficients include the
complete position and length integrations. The [bounds](prism_bound.json)
give

| Power | Strict lower bound after scaling by $10^{40}$ | Strict upper bound |
|---:|---:|---:|
|2|$-4117803197883148595241453207097$|$1093213744304132018089594610100$|
|4|$20708993580778736043380777933$|$215969752855014390784943037969$|
|6|$-868849394155757223480717561$|$-868849394155757223480717560$|

Thus the full quartic coefficient of this face is **positive** and
its sextic coefficient is negative. The quadratic coefficient has
undetermined sign. For $s=N^2$, let $U(s)$ be the quadratic with the
three integer upper bounds as coefficients in increasing degree.
Then
$$
 U(256)=-559443420203889338997293681996,\qquad
 U'(256)=-228881136952733307637184352751.
$$
The leading term is negative. The whole face and its first six
rank derivatives are therefore strictly negative for $N\ge16$.
Indeed write the expression as $N^2$ times a quadratic in
$N^2-256$. All three new coefficients are negative by these
same tests. Each product of powers of $N$ and $N^2-256$ has
nonnegative derivatives there, with a strictly positive contribution
before sign from at least one product for each order through six.

## The remaining 41 monomials

The [driver](prism_bound.py) recovers the signed weights of the
208 exponents by summing all ties again. The 41 complementary
vectors are disjoint from the 167 already integrated by the prism
method. For one such logarithmic power vector $a$, let $F(a)$
denote the integral of the corresponding positive monomial over
the tree determinant to power $q=15/2$, before dividing by
$\pi^3$. Use the [original seven vertices](prism.md#the-initial-face-and-two-stars)
and all fifteen conductances, so $\sum a_i=6q$.

The [integer check](prism_bound.cpp) starts with the upper binary
logarithm of $\prod_i\Gamma(a_i)/\Gamma(q)$ using the
[directed tables](../cartan/star_bl.py). It bounds the remaining
Gaussian integral by the [Riesz elimination](../cartan/riesz_mesh.md)
with the [geometric inequality](../cartan/star_bl.md), using
the same integer routine as the [disk calculation](../cartan/riesz.cpp).
It takes the least successful cost among the electrical trial orders
with 40 initial updates and invokes the fallback on failure. Each row
must give a finite certificate. The table unit for the logarithm
is $1/65536$ and the exponents use the $1/1024$ grid. All initial
powers lie between one and seven. There are at most four elimination
steps, six final triangle entries and sixteen initial gamma entries.
The [logarithm bounds](../cartan/primal_prices.md) thus give magnitude
below $(4\cdot729+22\cdot20)65536<2^{28}$.

For the resulting integer $y$ let $r$ be its least nonnegative
residue modulo 65536. The upward table entry at $r$, multiplied by
$2^{(y-r)/65536-48}$, bounds $F(a)$ from above. Divide by the cube
of the lower Machin endpoint for $\pi$. Multiply by the signed
coefficient, adding only negative prices to the lower sum and
positive prices to the upper sum. Add these to the strict
[167-term intervals](prism_lower.json) with outward integer
rounding. The earlier six-term result is already included.

These signs apply to a specified face of the physical numerator.
Terms of lower face degree are still required for the full core.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B prism_bound.py | cmp - prism_bound.json
~~~
