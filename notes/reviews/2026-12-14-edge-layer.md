# Checking the next two-star layer without a truncated calculation

The [replay](2026-12-14-edge-layer.py) takes a single exact value of the
full nineteen-segment integral polynomial per label. It checks the
coefficients of both degrees 24 and 23 in the two-star scaling of
[the main calculation](../../explore/five-d-cs-costello/order-six/paired-extra/edge_layer.md).
The [signed matrix calculation](2026-12-14-stars.md) is run with
**all costs zero**, so it includes every partition and every lower
power before the two leading coefficients are extracted. The point
is $T_i=1+((2i+5)\bmod7)$ with lengths on $6,7,9,10,13,14$
multiplied by a common $z$. This checks the two coefficient
polynomials at one point each, in addition to the algebraic
verification of the two exact polynomial divisions.

Here is an explicit separation bound. Multiplying the position
polynomial by $D=4389396480000$ clears denominators on all six
labels. Indeed this is eight times the moment denominator, and
the section monomial times the sixth power of the cotree
polynomial is primitive over the integers. The result has degree
at most 24 in $z$. On $z=1,\ldots,25$ every length is in $[1,175]$.
Thus $U\le1104\cdot175^6$. At positive lengths the signed tree
cut formula gives $|h_i|\le U$ since each charge distribution
has positive and negative parts of mass at most one. Also
$|J_{ij}|\le U$ by Cauchy–Schwarz in the inverse cycle metric.
Indeed $T_i C_i C_i^{\mathsf T}\le M$ gives
$C_i^{\mathsf T}M^{-1}C_i\le1/T_i$. Each cycle minor has absolute
value at most one. There are at most $3^{14}$ ordered partitions
and fifteen pairing terms. Hence the absolute value of the
cleared polynomial at each sample is bounded by
$$
 D\,3^{14}\,15\,(1104\cdot175^6)^5\,175^4.
$$
The powers $8+3-6=5$ come from the eight currents, three pairs
and denominator. We used that the simplex volumes are at most
one and $T_{14}\ge1$.

Every coefficient of each Lagrange basis polynomial at the
25 samples is bounded by $26!$, since the absolute coefficient
sum in its numerator is at most $\prod_{j=1}^{25}(1+j)$ and
the denominator is a nonzero integer. Multiplying the previous
bound by $25\cdot26!$ gives a 466-bit upper bound $B$ on the
absolute integer coefficients. Evaluate directly at $z=2^{512}$.
After division by $z^k$, terms of degree less than $k$
contribute in absolute value at most $B/(z-1)<1/2$.
Rounding to the nearest integer for $k=24,23$ therefore
recovers both leading coefficients exactly. The [receipt](2026-12-14-edge-layer.json)
agrees on all six labels. All 94 final moments in the two
new groups belong to the [460 reversed-order checks](2026-12-14-extreme.md).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-14-edge-layer.py | cmp - 2026-12-14-edge-layer.json
~~~
