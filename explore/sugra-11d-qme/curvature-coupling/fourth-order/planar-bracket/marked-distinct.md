# A cubic Moyal insertion on three distinct hard edges

The [nine distinct-edge classes](soft_distinct.md) and [the common vertex](soft_common.md)
account for the last 92 of the 200 graph and soft-input choices in the
[marked four-loop contact](marked-four.md). Before multiplying by
$(384/\pi)^2$, their subtotal is
$$
 \begin{aligned}
 &-\frac{1017626685216702997425350245826629923606869}
         {54511107212396263855199542502805521049600000000}\pi^2\\
 &\qquad+\frac{39019331953111576842265297861460932933}
         {20628901093231752233086937795477372928000000}\pi^4<0 .
 \end{aligned}
$$
In class order $10,12,13,15,19,21,28,31,32,33$ the signs are
$-,-,-,+,+,+,-,-,-,-$. The [receipt](marked_distinct.log) gives the
two period coordinates for each class, including all orientation and
symmetry factors.

## Differentiating the marked product

Use the [two orders of insertion](soft_distinct.md#the-two-orders-of-insertion)
and the [soft position integral](soft_distinct.md#the-determinant-and-its-derivative)
$\mathcal I_g$. Write $Z_v$ for the area multiplied by the cycle determinant
$U$ at one of the nine nonsoft vertices. With $b_g,d_g$ the two bare
coefficients there, let
$$
 C=\sum_{\substack{Q,g\\\mathrm{cyclic\ hard\ orders,\ core\ edges}}}
        \mathcal I_g(d_g),
 \qquad F_v=\sum_{\substack{Q,g\\\mathrm{cyclic\ hard\ orders,\ core\ edges}}}
        b_g\mathcal I_g(\dot Z_v).
$$
Here $\mathcal I_g(\dot Z_v)$ includes the step on the far side of a
coincident hard mark. Use $Z_v$ at zero soft momentum in all the products
below. The unmarked numerator after the soft integral is
$$
 C\prod_v Z_v+
 \sum_{\substack{v\\\mathrm{nonsoft\ vertices}}}F_v\prod_{j\ne v} Z_j.
$$
The bare coefficient and soft area both vanish at zero. Cubing the soft
area therefore starts at fourth order. A cubic insertion on any other
site multiplies the product by its squared area. For
$S=\sum_{\mathrm{nonsoft\ vertices}\ v} Z_v^2$ the marked numerator is
$$
 \boxed{\displaystyle
 S\left(C\prod_v Z_v+
 \sum_{\substack{v\\\mathrm{nonsoft\ vertices}}}F_v\prod_{j\ne v} Z_j\right)
 +2\prod_v Z_v\sum_{\substack{v\\\mathrm{nonsoft\ vertices}}}F_v Z_v .}
$$
The last term makes the weight three when the differentiated and cubed
areas coincide. The change in the centering determinant multiplies
a vanishing quadratic coefficient by the same cycle identity as before.
For class 33 the linear bare term vanishes, so all $F_v$ are zero.
Its three marks are on edges $(0,1,2)$ of the bipartite core.
The six surviving splits give graph 45, soft label 9. Division by twelve
automorphisms gives $6/12=1/2$ as for the four-input graph.

Include the three hard length factors $T_eT_fT_h$ and multiply by
$-P/(4|\operatorname{Aut}\Gamma|)$ with $P$ the flag sign in the
[original table](soft_distinct.md), $P=-1$ for class 33.
The soft length is already in $\mathcal I_g$. Twelve scaled areas
give length degree $9+12\cdot4=57$ before the four position Jacobians.
The pole is $11/2+12=35/2$ and the total of all nine period indices
is $57+4+9=70$. On an edge subset of cycle rank $r$, the bare
index sum is strictly greater than $11r/2$ for every proper nonempty
subset. The [bare support test](soft_distinct.md#polynomial-and-convergence-checks)
covers 83,922 powers in the first nine classes and 4,320 in class 33.
Each area adds at least $r$ powers on the subset, including when varied.
This gives the strict bound $35r/2$ before taking the moments.

## Exact integration

Group differentiated vertices by orbits as in the [unmarked calculation](soft_distinct.md#the-three-hard-fractions).
For each group multiply the six spectator areas by $S$, then pair with
the remaining three-site expression. Include $C$ just once. For the
extra term, use six, two and one spectator areas respectively, with
the last factor multiplying twice the weighted sum of $F_v Z_v$.
The weights are the orbit lengths. Thus the 20 unmarked groups give
20 products with $S$, nine derivative products and one more product
with $S$ for class 33.

For each of the three fractions the two sides are paired by the
shifted Legendre moments
$$
 \int_0^1 x^i x^j\,dx
 =\sum_{\substack{0\le l\le\min(i,j)\\\mathrm{Legendre\ degrees}}}
 \frac{(2l+1)(i!j!)^2}
 {(i-l)!(i+l+1)!(j-l)!(j+l+1)!}
 =\frac1{i+j+1}.
$$
For fixed powers of the three marked lengths let $m_i$ be the maximum
resulting power of fraction $i$. Clear
$D=\prod_{i=1}^3\operatorname{lcm}(1,\ldots,m_i+1)$, which divides
$720720^3$ since each $m_i\le15$. For each input block, take the sum
of absolute coefficients and also its maximum after summing absolute
values over fraction powers at fixed length powers. Call these $N,L$.
For two blocks contributing to one output block the absolute value of
each integrated coefficient is bounded by
$\min(N_1L_2,N_2L_1)$ since all monomial integrals are at most one.
The [native calculation](marked_convolve.cpp) adds these bounds over
block pairs and multiplies by $D$.

The first two factors are multiplied over the integers. For the last
pairing, take successive distinct primes below $2^{16}$ until their
product exceeds twice the cleared bound. The centered residues of the
Legendre moments have magnitude at most 32,760. The number of products
summed at any one address is less than $2^{33}$, hence signed 64-bit
accumulation suffices. Reconstruct the signed integer on the union
of the nonzero supports over the primes, including zeros at earlier
primes. The common denominator over the blocks divides $720720^3$.
The code checks the signed 128-bit bound after this rescaling.
The [angular integrals](angular.md) give both period coordinates
with the last length power restored by homogeneity.

## Replay

The first command checks the incoming flags and orbits, all 120
insertion sites and 720 hard assignments, the marked thirteen-edge
determinant, the bare support bounds and small products including
vanishing residues. The second reassembles the ten classes from the
30 integrated products. The last regenerates the full 5,351,703,054
nonzero length monomials across those products. Each product is also
checked at two length tuples by direct fraction integration with
monomial moments. Use Python with python-flint, SymPy, NetworkX,
a little-endian C++20 environment with GMP and its C++ interface,
and the [angular dependencies](angular.md#replay). Run one product
with e.g. `--case 10x`. On Apple M4 the optional `--sme` selects the
512-bit integer matrix implementation used for the full integration.

~~~sh
set -eo pipefail
python3 -IB marked_distinct.py | cmp - <(head -13 marked_distinct.log)
python3 -IB marked_distinct.py --sums marked_distinct.log | cmp - <(tail -11 marked_distinct.log)
python3 -IB marked_distinct.py --full --threads 4 | cmp - marked_distinct.log
~~~
