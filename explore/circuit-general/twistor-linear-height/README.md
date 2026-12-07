# A new five-loop twistor integral and a smaller exact coefficient bound

The original twistor graph 58 has the complete bare kernel

$$
\boxed{
K_{58}=\frac{290848156241}{4938071040000}
       -\frac{37390357}{762048000}\zeta(3).
}
$$

Its original edge order, orientation, root and all balanced sources are kept.
In the original grounded labeling the sources are

| Vertices | Sources |
|---|---|
| 0, 1, 2, 3, 4 | $(0,0,0)$ at each vertex |
| 5 | $(2,-3,-1)$ |
| 6 | $(-1,3,-1)$ |
| 7 | $(0,-1,0)$ |
| 8 | $(0,-2,-3)$ |
| 9 | $(1,3,-2)$ |
| 10 | $(-1,2,0)$ |
| 11, the grounded vertex | $(-1,-2,7)$ |

These sum to zero. There are 16 original edges, five loops and three
holomorphic directions. The scalar reductions terminate on the tetrahedron.
The exact defining-series bounds for the zeta value give

$$
-\frac{43163}{500000000}
\ \le K_{58}\le\
-\frac{37691}{500000000}<0.
$$

The [complete record](case_058.json) and [all signed coefficients](case_058.txt.gz)
contain 174,684 interpolation slots, of which 22,560 are nonzero. The recorded
denominator is 466,560,000. There are no remaining period integrals. This adds
one to the 135 explicitly tabulated historical twistor kernels; 419 remain
untabulated. The general arbitrary-source wheel formula was already proved
in the [earlier calculation](../twistor-wheel-periods/README.md).

## Coefficient bounds without expanding the determinant

Retain the notation of the [reciprocal reconstruction](../series-fibres/RECIPROCAL.md):
$P=U^{n+H}D$ is the original polynomial, $R_c$ is a chain resistance,
$x_e$ is its nonnegative barycentric fraction, and $Q$ is the reciprocal
polynomial after the fractions are integrated. The [linear-current identity](../../nonSP/verify/k4_periods/README.md#a-linear-determinant-for-the-current-numerator)
expresses $P$ as an explicitly rational prefactor times a homogeneous linear
determinant of size $n^2-1$. The prefactor is obtained from the constant-column
pivot determinant and the denominators of its exact row elimination.
[Implementation](linear_height.py)

On the complex torus $|R_c|=1$, an entry of this linear matrix obeys

$$
\left|\sum_e
 (\text{coefficient of }t_e)\,R_{c(e)}x_e\right|
\le
\sum_c\max_{e\in c}
 \left|\text{coefficient of }t_e\right|,
\qquad \sum_{e\in c}x_e=1.
$$

This gives an integer modulus bound for every matrix entry. The Hadamard
inequality bounds the squared determinant by the product, over rows, of the
sums of squared entry bounds. Applying the same inequality to columns gives
a second bound; use the smaller product. Both are independent of the chain
fractions. Integrating over the simplices multiplies the bound for the
absolute determinant by

$$
\prod_c\frac1{(L_c-1)!}.
$$

The multivariate Cauchy coefficient formula on the chain-resistance torus
then bounds each coefficient of the integrated polynomial. Reciprocal
inversion only reverses its exponents, so the same bound applies to $Q$.
There is no denominator to estimate on this torus: the linear-current
identity is a polynomial identity before the bound is applied.

The [exact Dirichlet denominator](../series-fibres/RECIPROCAL.md#4-exact-denominator-of-the-integrated-coefficients)
makes every coefficient integral after multiplication. Multiply the bound
by this denominator, then round upward using an exact integer square-root
comparison. For rational sources the code first clears denominators
separately in each holomorphic direction. The product of their $n$th powers
is included in the output denominator. Dependent constant columns give the
zero polynomial and coefficient bound zero.

For graph 58, the linear determinant has size 24, its prefactor is 9, and
the simplex volume is $1/4$. The smaller squared Hadamard bound is

$$
22248353084561945750219470684028928000.
$$

Consequently every coefficient, after multiplication by 466,560,000, has
absolute value at most

$$
\boxed{4951524753778381712163587860}.
$$

The three reconstruction primes give the strict uniqueness inequality

$$
\begin{aligned}
2147483647\cdot2147483629\cdot2147483587
 &=9903519940736477367306812281\\
 &>9903049507556763424327175720\\
 &=2\cdot4951524753778381712163587860.
\end{aligned}
$$

Thus all coefficients are uniquely reconstructed after three primes. The
largest absolute signed coefficient is 24,047,100,180,000. That observed
maximum is a check, not the stopping criterion.

## Independent checks and replay

Two independent rational chain-fraction integrations each use 894 nodes,
retain the full contracted current determinant and reproduce the reconstructed
polynomial:

| Core conductances | Reciprocal numerator |
|---|---:|
| $(1,1,1,1,1,1,1,1,1,1)$ | $286665663/800$ |
| $(1,2,3,1,2,3,1,2,3,1)$ | $-635308122193/2400$ |

All 31 selected scalar powers also agree with the separate original period
dispatcher. Two original grounded-Laplacian evaluations reproduce the
algebraically normalized linear determinant. Each reconstruction prime has
two homogeneous checks outside the interpolation grid; the full support
mask is checked before the period contraction.

The [independent height checks](checks.json) compare every coefficient of
four complete small polynomials, including nonuniform rational source
denominators. They also verify a dependent-column zero and all 1,013,328
stored coefficient slots in four previous five-loop calculations. The new
bounds give the following deterministic reconstruction counts:

| Historical graph | Previous bound, bits | New bound, bits | Previous primes | New required primes |
|---:|---:|---:|---:|---:|
| 56 | 257 | 107 | 9 | 4 |
| 83 | 263 | 115 | 9 | 4 |
| 245 | 254 | 104 | 9 | 4 |
| 437 | 268 | 125 | 9 | 5 |
| 58, new | 252 | 92 | 9 | 3 |

From the repository root, with the dependencies used by the existing
twistor and series-fibre calculations:

```sh
python3 explore/circuit-general/twistor-linear-height/verify.py
python3 explore/circuit-general/twistor-linear-height/integrate.py 58
python3 explore/circuit-general/twistor-linear-height/integrate.py 58 --recompute
```

The last command repeats every modular cubature. Supplying `--checkpoint`
keeps geometry-fingerprinted modular coefficients; each reused array must
pass its checksum, provenance and a fresh homogeneous evaluation. The
height proof is regenerated independently of those arrays. General new
first-current tensors are not computed by this packet.
