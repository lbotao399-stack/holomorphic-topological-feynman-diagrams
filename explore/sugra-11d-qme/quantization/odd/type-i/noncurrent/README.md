# Two gauge slots modulo the current

Take the [order-three difference](../high/README.md) at $q=2$, projected modulo the current. The high two-form calculation leaves $r\le3$ with $h+r=7$. Here $h$ counts vector slots and $r$ counts closed two-form slots. The differential is
$$
 \delta=d_{\rm Lie}-G\partial_b,\qquad
 G=\operatorname{tr}(\partial JX\wedge\partial JX).
$$
The form count stays fixed under transport and drops by one under the gravitational substitution. Keep the same positive vector and gauge jets as in the [comparison](../comparison.md).

## Relative momentum

Write the gauge momenta as $p_\pm=L/2\pm k$, where $L$ is the negative sum of the spectator momenta. Antisymmetry makes the symbol odd in $k$. Positivity requires it to vanish at $k=\pm L/2$. A purely linear symbol satisfying this condition is exactly a current. Indeed its coefficient passes the gradient test with total momentum $L$, hence factors through $L\wedge k$. The [translation bound](../../../wall/current.md#integration-and-gradient-shifts) applies at $5(3+h)>5+5h$, including the cut to vector jets of order at least two.

Thus every odd relative degree $d\ge3$ has arbitrary spectator coefficients. For a symmetric $d$-linear coefficient $T$, use the lift
$$
 T(k^d)-T((L/2)^{d-1},k).
$$
The linear correction stays linear under the differential. No spectator translation relation remains, since the total gauge momentum has been eliminated.

First take strict vector jets. Let $a_i+1$ be the derivative order of the $i$th vector, $a_i\ge1$, and $c_j$ the derivative order of the $j$th two-form, $c_j\ge0$. Then
$$
 d+\sum_{i\in\text{vectors}}a_i+\sum_{j\in\text{forms}}c_j=15-2r.
$$
Each invariant contracts $h$ vectors and takes three determinants of the remaining covectors. A determinant takes at most one $k$, so $d\le h+3$ and $d\le9-r$. The [character calculation](dimensions.py) includes $d=9$ and finds zero. It uses the $19$th-root version of the [five-variable formula](../comparison.md#finite-rank-witnesses), with $H_d$ for the gauge pair, exterior powers on equal-order spectators, and no translation factor. The total weight is fifteen. For $h\le8$ the lowest possible Laurent exponent including the Weyl factor is $-8-4>3-19$, excluding aliasing. Having fewer than five available labels for a determinant gives zero already before antisymmetrizing.

## Differential on the waves

Use wave momenta $q_i$, transverse polarizations $v_i$ for vectors and values $q_j\wedge u_j$ for forms. Number the slots from zero, vectors first. To insert the vector $i$ of order $a_i+1$, replace its momentum by $zq_i$ and extract the coefficient of $z^{a_i+1}$. With $i<j$ the vector bracket has momentum $zq_i+q_j$, polarization
$$
 q_j(v_i)v_j-zq_i(v_j)v_i
$$
and sign $(-1)^{i+j}$. Put the result first among the vectors. For transport of a form in slot $j$ use the same momentum, potential
$$
 q_j(v_i)u_j-u_j(v_i)q_j
$$
and sign $(-1)^{i+1}$, replacing that slot. For the gravitational substitution with two vectors $i<j$ put a form first among the forms with this momentum, potential
$$
 zq_i(v_j)q_j(v_i)q_j
$$
and sign $(-1)^{i+j+h-2}$ with $h$ the target vector count. A common nonzero scalar in the gravitational substitution is absorbed by rescaling $b$. The two positive orders leave $a_i+a_j-2$ derivatives on the source form. Every permutation restoring the nondecreasing orders contributes its exterior sign.

On a degree-$d$ term $f(k)$, the two gauge transports are
$$
 (-1)^{i+1}\left[p_+(v_i) f(k+q_i/2)+p_-(v_i) f(k-q_i/2)\right].
$$
The degree-$d$ contribution contains only vector orders zero and one. At degree $d-e\ge3$ for positive even $e$ the result is
$$
 \frac{(-1)^{i+1}}{2^e}\left(
 L(v_i)[z^e]f(k+zq_i)
 + k(v_i)[z^{e+1}]f(k+zq_i)
 \right).
$$
In the first term $a_i=e-1$. Expand $L(v_i)$ as the negative sum over other spectators, lowering the derivative order of each selected slot by one in the source. In the second $a_i=e$.

## Linear vector jets

After common transport cancels, the order-one terms give the ordinary $\mathfrak{sl}_5$ action on the spectator and $k$ labels. The remaining terms above preserve strict cochains. Equivalently, the ideal of strict vectors has quotient $\mathfrak{sl}_5$, and $G$ requires two strict vectors. The cohomology in the linear-vector direction therefore gives invariant strict cochains tensored with $H^*(\mathfrak{sl}_5)$. This uses finite-dimensionality at fixed weight. The positive degrees relevant here are $3,5,7$. For a strict length reduced by three, the fixed-$r$ transport dimensions and ranks are

| $r$ | $h$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 3 | 1 | 16 | 1 | 15 |
| 2 | 2 | 34 | 0 | 34 |
| 1 | 3 | 27 | 0 | 27 |
| 0 | 4 | 11 | 0 | 11 |

For reductions by five or seven every strict dimension is zero. Filtering by form count now eliminates the positive linear-vector contributions.

## Gravity and the three possible classes

Take the quotient of the strict complex by $r\le1$. At $h+r=7$ the two transport tests, with all relative degrees coupled, give the following bounds.

| $r$ | $h$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 3 | 4 | 1579 | 679 | 897 |
| 2 | 5 | 10432 | 3257 | 7175 |

The first row alone leaves at most three classes. On both rows together the incoming differential has rank at least $679+3257$ by triangularity. The outgoing differential with the gravitational substitution from $r=3$ to $r=2$ has rank at least $8075$. Thus
$$
                  1579+10432-(679+3257)-8075=0.
$$
In particular the test does not require a separate vanishing statement for transport at $r=3$. After lifting a cancelling generator from these two rows, the remaining two fixed-count tests use only transport.

| $r$ | $h$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 1 | 6 | 27295 | 6290 | 21005 |
| 0 | 7 | 23014 | 3924 | 19090 |

Both deficits vanish. Each rank is a lower bound in characteristic zero. The square-zero identity hence proves exactness in the required degree. Together with the linear-vector calculation this shows that the difference at two gauge slots can be reduced to a current for every $r$. Each lifted generator has at most three forms so it preserves the prior reduction at larger $r$. The remaining test is in
$$
               F\otimes\Lambda^r F\,/\,\Lambda^{r+1}F ,
$$
where $F$ denotes the closed two-form jets. No vanishing in this latter module was used.

## Rank witnesses

[Wave symbols](waves.hpp) use determinants and pairings with equal-order antisymmetrization as above. Select independent columns by modular evaluation. The [differential](solve.cpp) is computed at arbitrary transverse waves over $\mathbb F_{17}$. To extract degree $e$ from a polynomial $p(z)$ of degree at most $m$, take a divisor $s$ of $16$ with $s>\max(e,m-e)$ and use
$$
               [z^e]p(z)=\frac1s\sum_{z^s=1} z^{-e}p(z).
$$
The inequality excludes every other exponent with this residue. The transverse samples lift to rational vectors by solving one component at nonzero momentum. A zero momentum can be kept zero. All exterior permutations and linear substitutions are defined over the local ring at $17$, including the choice of a scalar in front of $G$.

[Elimination](matrix.hpp) uses the prime field. A product in a single-precision matrix multiplication has inner length at most $160$ with entries in $0,\ldots,16$. Every partial sum is a nonnegative integer at most $40960<2^{24}$ and therefore exact. On ARM the optional vector kernel sums logs of nonzero field elements with generator $3$. It reserves $255$ for zero. The largest ordinary sum of logs is $11\cdot15<255$, and the sum of the decoded terms is bounded by $4095\cdot16<2^{16}$.

Run `python3 -IB replay.py` with C++20 and BLAS to reproduce the [bounds](verify.log). The output gives the included interval of $r$, the source value of $h+r$, a degree selector (zero takes every relative degree), the source dimension and the rank witness. Sampling fewer target waves in the two largest outgoing tests suffices for lower bounds. The replay checks each rank against the saved value.
