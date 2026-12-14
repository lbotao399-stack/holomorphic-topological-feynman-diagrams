# Checking the prism on core 59

I checked the [sixth-power calculation](../../explore/five-d-cs-costello/order-six/paired-extra/prism.md)
including its sign. The [segment determinant](2026-12-14-stars.md)
on graph 3691, word 0312, at cost $-28$ gives 32 tied partitions
and 132 terms before division and integration. Its six coefficients
are exactly $1/28800$ on the squares of $T_3,T_5,T_{10}$ and
$1/14400$ on the three cross terms after the common monomial.
The sixth weight is $-1$. To infer the complete sixth-rank face
the main calculation additionally checks that the fourteen other
sixth-weight labels have strictly higher cost. This test is specific
to that rank channel.

The [independent integration](2026-12-14-prism-wheel.py) removes a
trivalent vertex by listing its incident links, then distributing the
quadratic powers by ordered products of pairs of opposite links.
It computes every beta multiplier on a merge from its two individual
input powers. The first two removals have excess two. Inversion
centered at vertex 2 replaces its incident edges by links to 0 with
the complementary vertex sums. The old and new tree integrals have
the same position integral and differ by the gamma ratio in the
prism proof, since the fixed unit edge can be reassigned to
normalize the total.

For the remaining graph construct the dual by listing, for each
link, the two triangular faces containing it. The face $134$ touches
$130,140,534$. Its removal merges only the pair $130,140$ and adds
the two spokes from these faces to $534$. Duality complements the
powers **before** this third star calculation. The merge pairs
a half-integer and an integer, giving no power of $\pi$. The
initial inversion ratio has four excess half-integer gamma
arguments, while the four final spoke factors have two. Thus
the cubic detector's $\pi^{-3}$ is exactly absorbed. There is
no diagonal, so [the ordered integral](2026-12-14-wheels.md)
uses zero shift. The multiplicity, angular factors and radial
normalization are as there, including the factor eight from
three free radii. The last radial measure is independent of which
rim vertex is fixed to unit length.

The [receipt](2026-12-14-prism-wheel.json) retains the separate
values for the six exponent lists in the order of the direct
determinant. The 960 terms use 492 distinct wheels. The
ordered integrals run through 3,260,544 terms. The minimum
doubled gap is four. All six values and their weighted sum
agree with the prism calculation.

~~~sh
python3 -B 2026-12-14-prism-wheel.py | cmp - 2026-12-14-prism-wheel.json
~~~
