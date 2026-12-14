# Sign of the integrated irreducible class 1099

In the [disk normalization](disk_map.md#matching-forms-with-their-signs)
the full sum on the fan class satisfies
$$
 \boxed{\displaystyle
 10^{13}\frac{8\pi^3}{15}\big(T[539]+T[611]+T[2033]\big)>27312.}
$$
This sign survives the cancellation between two orientations.
The class representative in the [centroid frame](../planar/triangle/moving_sign.md)
has both signs even after integrating any one length.
Here all seventeen projective integrations are included.

## Three common elementary integrations

In the [fan notation](fan.md#a-common-network) write $R=Ur$.
The absolute density on 611 in units of $15/(8\pi^3)$ is
$X^2 v_0 R^2/U^{15/2}$. On 2033 keep only the second term of
(2). Its density in the same units is
$$
 \frac{x_0^2 X R^2}{5U^{15/2}}
    \sum_{i,j=2}^5 u_i v_j\operatorname{adj}(N')_{ij}.
$$
All summands are nonnegative by inverse positivity. Keep only
$i=j=2$ and $i=j=5$. Disk 539 is strictly positive by (9) and
may be discarded entirely for a lower bound.

Put $a_1=u_1+x_0,\ a_5=u_5+x_5,\ v=v_0+v_6$, and
$a_i=u_i$ for $2\le i\le4$. The fifteen weights are now
$a_1,\ldots,a_5,v_1,\ldots,v_5,x_1,\ldots,x_4,v$.
These determine $M$ and $N'$ because all boundary vertices
are grounded. In addition take three independent ratios
$$
           \alpha=x_0/a_1,\quad \beta=x_5/a_5,\quad\gamma=v_0/v .
$$
Their Jacobian contributes $a_1a_5 v$ in ordinary volume and
hence also in radial volume since the ratios are scale invariant.
With $D=\operatorname{adj}(M)$,
$$
 R=x_0x_5D_{1,5}+x_0v_6D_{1,H}+x_5v_0D_{H,5}+v_0v_6D_{H,H}.
$$
The four polynomials multiplying the ratio monomials in $R$
have strictly positive coefficients on their supports, checked by
integer determinant expansion. For each of the ten unordered
products in $R^2$ take the exponents of
$\alpha,\beta,\gamma,1-\gamma,1-\beta$ and add
$(2,2,1,0,0)$ for 611 or $(3,1,0,0,\mathbf1_{i=5})$ for 2033.
If the resulting tuple is $(k,l,r,s,j)$ the exact integral on
the three unit intervals is
$$
      \mathrm B(k+1,1)\mathrm B(l+1,j+1)\mathrm B(r+1,s+1).
$$
Include the factor two on the six mixed products.

## Certified monomial integrals

Expand the three resulting numerators with the Jacobian above,
adding one to each remaining exponent to use logarithmic volume.
Each exponent list has fifteen entries between one and seven
and sum 45. The denominator is $U^{15/2}$ with 1,463 distinct
squarefree terms of degree six in $U$, each with coefficient one.
The [replay](fan_bounds.py) uses one hexadecimal digit per exponent,
with $a_1$ least significant. For the two lower rows the product
is formed by sorting and collecting the sums of exponent lists.
The two residual factors $a_i v_i\operatorname{adj}(N')_{ii}$
have 41 and 56 terms respectively. All products and additions
of coefficients are checked in unsigned 64-bit arithmetic.

| Contribution in units of $15/(8\pi^3)$ | Common divisor | Terms | Bound multiplied by $10^{13}$ |
|---|---:|---:|---:|
| $-T[611]$ | 21600 | 104965 | $<46568$ |
| $T[2033]$ at $i=j=2$ | 3600 | 841359 | $>29767$ |
| $T[2033]$ at $i=j=5$ | 108000 | 994560 | $>44113$ |

The [upper verifier](fan_upper.inc) uses the
[sequential Hölder bound](holder.md#sequential-hölder-inequality)
with exponent $15/2$, fifteen lengths and fourteen successive
integrations. On each monomial its law on the 1,463 sets has
positive masses of denominator $15\cdot2^{48}$ and exact
marginals twice the exponent divided by fifteen. Among fifteen
orders, the selected order is certified by the same integer
entropy and conditional variance bounds. Each weighted sum in
units of $2^{-100}$ is checked against unsigned 128-bit overflow,
then divided by the common divisor and rounded upward.

The [lower verifier](fan_lower.inc) applies the
[Gaussian trial bound](gaussian.md#trial-measures) in fourteen
variables, fixing the last logarithmic coordinate. Its triangular
matrix and shift have denominator $4096$ and entries bounded in
magnitude by 64 and 128 respectively. Thus the integer Gram
entries have magnitude at most $14(64\cdot4096)^2<2^{40}$.
Even with all fourteen double exponents bounded by 14, the sum
of absolute contributions to the exponent numerator is less than
$$
 14\cdot15\cdot4096\cdot(128\cdot4096)\cdot14
 +14^2\cdot14^2\cdot2^{40}
 +6(225\cdot4096\cdot128\cdot4096+(30\cdot14^2+225)2^{40})
 +15\cdot450\cdot2^{40}<2^{58}.
$$
Each integer trial length is at most 1024. The fixed-point
exponential denominator therefore sums to less than
$1463\cdot1024^6\cdot2^{53}<2^{124}$. The remaining computations
use arbitrary precision integers. For the squared bound the scale
factor is $(4\pi e/15)^{14}2^{24\cdot15-12\cdot28}10^{70}$,
using the same lower rational replacements for $\pi,e$ as in
the Gaussian calculation. Each term is rounded down in units
of $10^{-35}$ before dividing by the common divisor and rounding
down again. No trial was omitted. Floating point chooses trials
and orders only. The [integer receipt](fan_bounds.json) gives
$29767+44113-46568=27312$.

~~~sh
python3 -B fan_bounds.py | cmp - fan_bounds.json
~~~
