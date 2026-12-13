# A strict sign at every rank for the nine two-arm contacts

Let $D_0,D_2,D_4,D_6$ be the coefficients of the
[physical two-arm sum](../two.md), including all signed input
assignments, trace tensors and graph symmetry divisors. As there,
remove the common geometric $\pi^2$ and leave the heat factor and
determining divisor 64 unapplied. Then **every one of the four
coefficients is strictly negative**. In particular the degree is six.
For every real $N$,
$$
\begin{aligned}
 -10^{20}\big(D_0+D_2N^2+D_4N^4+D_6N^6\big)
 > {}&11769454900223+3211346901725N^2\\
     &+668961519339N^4+17147146202N^6.
\end{aligned}
$$

The same strict sign holds for each family of three graphs separately.
The families at 59 and 286 have degree four and the family at 383
has degree six. In the normalized sixth-order checkpoint these graphs
contribute $(D_0+D_2 N^2+D_4 N^4+D_6 N^6)/(64\pi)$.
Other contact families can still cancel this contribution.

[Integer witnesses](witnesses.json) · [Exact verifier](verify.py) ·
[Coefficient bounds and digests](verified.json)

## Integrated relations

Use the nine resistances $T_0,\ldots,T_8$ of each family.
Write $T^p=\prod_i T_i^{p_i}$. The core denominator is
$U=\sum_u T^u$ where $u$ is the indicator of the complement of
a spanning tree. The two marked edges are 0 and 1. For the numerator
$\sqrt{T_0T_1}\,T^p$ the vector of doubled Schwinger indices is
$$
 \beta_i(p)=2p_i+2+{\bf1}_{i<2}.
$$
Let $I_q(p)$ be the projective integral of this numerator divided
by $U^q$. We use it at $q=11/2,13/2$ and require
$\sum_i\beta_i(p)=8q$. A proper nonempty edge set $S$ has cycle
rank $h(S)$ equal to its size minus its maximal forest size.
Strict convergence is certified by
$$
 \sum_{i\in S}\beta_i(p)>2q h(S)
$$
on all 510 such sets, by the [ordered-sector formula](../two_series.md).
All integrals in the certificates satisfy these inequalities.
The integral is unchanged by fixing a different resistance to one,
or by a graph automorphism preserving the unordered marked pair.
Write $[p]$ for the lexicographically least exponent in this orbit.

Fix $T_8=1$. For a convergent primitive at $q=11/2$ differentiate
in any slot $0\le i<8$. The fundamental relation is
$$
\begin{aligned}
0&=\int 2\partial_{T_i}
 \left(\frac{T_i\sqrt{T_0T_1}\,T^p}{U^{11/2}}\right)
 \prod_{j<8}dT_j\\
 &=\sum_u \big(\beta_i(p)-11u_i\big) I_{13/2}([p+u]).
\end{aligned}
$$
To see this without a regulator, at fixed positive other times
$U$ is affine in $T_i$ with both coefficients positive.
The endpoint powers of the primitive inside the derivative are
$\beta_i(p)/2>0$ at zero and $(\beta_i(p)-11)/2<0$ at infinity.
The second strict inequality follows from the complement of the
single edge. Each new integrand before the numerical coefficient
is the old integrable density times $T^u/U\le1$. Thus all terms
are absolutely integrable and the derivative has zero integral.
Equivalently each complement $u$ meets $S$ in at least $h(S)$
places, so every shifted power satisfies the strict inequalities.

## Reading the sign certificates

For each family and each degree $j$ write $c_r$ for the corresponding
last-array entry of [the integrated moment table](../two.json),
indexed by $r$ with doubled powers $\beta(r)$. Missing rows mean zero.
For the **negative** of the family coefficient the witness gives
a positive integer denominator $d$ and integer vectors $w_p$ of length
eight. Each nine-digit key spells out the nonnegative exponents of $p$
in order. Accumulate the integers
$$
 b_r=-d c_r-
 \sum_{p,u:\ [p+u]=r}\ \sum_{i=0}^7
 (w_p)_i\big(\beta_i(p)-11u_i\big).
$$
The verifier checks divisibility, then $b_r\ge0$ for every row,
including those absent from the input, and $b_r>0$ for at least one.
By the integrated relations the negative of the coefficient equals
$\sum_r (b_r/d)I_{13/2}(r)>0$.

| Family | Power of $N$ | Primitive powers | Positive final rows |
|---|---:|---:|---:|
| 59–61 | 0 | 58 | 689 |
| 59–61 | 4 | 48 | 695 |
| 286–288 | 0 | 62 | 834 |
| 286–288 | 4 | 61 | 864 |
| 383–385 | 0 | 0 | 354 |
| 383–385 | 4 | 23 | 472 |
| 383–385 | 6 | 26 | 360 |

In the fifth line all coefficients after negation were already
nonnegative. Across the seven lines there are 278 primitive powers
and 4,268 positive terms counted by line. The smallest doubled
convergence margin is one, both on the primitives and on the final
rows. The verifier also checks the remaining degrees directly
on every input row. The coefficient at degree two is respectively
$131/192$, $19/192$ or $35/192$ times the degree-zero coefficient.
Degree six vanishes on both of the first two families.

To find the integer vectors I searched among canonical primitive powers
with $p_0,p_1\in\{2,3\}$, $0\le p_i\le2$ otherwise and $\sum_i p_i=12$.
I kept only convergent powers with enough of the shifted terms
$[p+u]$ in the input support. For the six certificates in table order
skipping the line without primitives, the required counts were
$25,25,25,15,40,40$. These count tree complements before identifying
the shifted orbits. Minimizing the sum of absolute multipliers
subject to nonnegative final rows gave candidate active constraints.
I solved a full-rank subset of the tight equations over the rationals
on the proposed support, cleared common denominators and checked the
entire integer system. Only this last system enters the proof.

## Rational lower and upper bounds

The previous step alone proves the signs. For quantitative bounds,
fix a positive final term with doubled powers $\beta$ and use the
nine sectors $T_j=\max_i T_i=1$ with unit-cube measures on the
other coordinates. Write $W=\prod_i T_i^{\beta_i/2-1}$ and use
$H=\prod_i T_i^{-\beta_i/52}$. On a given sector,
$$
 m=\int WH^{13}=\prod_{i\ne j}\frac4{\beta_i},\qquad
 s=\int WU H^{15}=\sum_u\prod_{i\ne j}\frac{52}{11\beta_i+52u_i}.
$$
With probability density $WH^{13}/m$ the variable $U H^2$ has
expectation $s/m$. Jensen's inequality for $x^{-13/2}$ yields
$$
 \int W U^{-13/2} > \sqrt{\frac{m^{15}}{s^{13}}}.
$$
Strictness holds since $U$ has distinct monomials even after
fixing $T_j=1$. The right side is rounded down in units of $10^{-20}$
by integer square root. For an upper bound replace $U$ by its
largest monomial and apply the [subset recurrence](../two_series.md)
for the zeroth moment. Every coefficient multiplying these estimates
is positive. Summing and rounding the total outwards gives the
two strict bounds for $-10^{20}D_j$ in the receipt.

## Reproduction

Only the Python standard library is needed for the verifier.
From this directory run

~~~sh
python3 -B verify.py > /tmp/fixed-rank-check.json
cmp /tmp/fixed-rank-check.json verified.json
~~~

The argument uses the original moment table as input. Its current,
sign, integration and colour checks are documented
[separately](../../../../../notes/reviews/2026-12-13-two-arm.md).
The positive expansions do not supply finite evaluations of the
eight reduced mixed representatives.
