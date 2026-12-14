# Four-interior integral with the triangle square insertion

Use $S_2=\sum_v\Delta_v^2$ in the [three-point recursion](README.md).
The [polynomial calculation](square.py) gives 171,227 surviving
weighted monomials in three grounded graphs. The [receipt](periods2.json)
reproduces the same support and input digest as [the independent
input stage](square.json). The sums below include the simplex
and Pfaffian factors in those coefficients.

| Missing pairs | Terms | Coefficient of $\pi^2$ | Coefficient of $\pi^4$ |
|---|---:|---:|---:|
| $45$ | 70,586 | $-91090335869279/2059587129600000$ | $1715104534961/382588157952000$ |
| $36$ | 86,493 | $1096894523521/8826801984000$ | $-412854725911/32793270681600$ |
| $36,46$ | 14,148 | $477095653/13730580864000$ | $542821/850195906560$ |

Dividing by the common $\pi^2$ of the disk normalization gives
$$
 \boxed{\displaystyle T_4(S_2)=
 \frac{494769851900713}{6178761388800000}
 -\frac{2325967248413}{286941118464000}\pi^2 .}
$$

Apply the [two independent vertices calculation](periods.md)
with $q=15/2$ and sum of indices $4q=30$. The two extra powers of
the grounded determinant in the denominator require the same
Gaussian identity in dimension 15. The triangle measure now has
$h=q-3/2=6$ in the notation of that calculation. The rational
gamma multipliers still leave $\pi^2$ overall before the disk
division. The [replay](periods2.py) checks all face margins and
the sign of each unweighted integral, and accumulates the two
coefficients using exact rational arithmetic. Repeated products
of the same two normalized stars share an expansion.

For the 14,148 terms with a bivalent vertex, both choices of
nonadjacent pair give the same answer. Eliminating the bivalent
vertex before applying the [tetrahedral cut](../../k4/period.md)
verifies each term again. In all three graphs the three alternate
anchor inversions of the [bare replay](periods.py) apply whenever
both independent vertices receive nonnegative powers on completion
at infinity. This gives 512,847 exact comparisons. For the remaining
278 terms at least one completed leg would have negative power.
The direct calculation still has positive legs on these terms.
All 278, and also every 199th term starting at the first within
each group, use a second evaluation with the original fraction-based
routine, for a total of 1,140 checks.

Run with the same compiler and Python dependencies as the numerator.

~~~sh
python3 -B periods2.py | cmp - periods2.json
~~~
