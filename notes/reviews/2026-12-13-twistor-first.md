# Original tree flows for the first six historical twistor tensors

The [replay](2026-12-13-twistor-first.py) agrees on all 288
oriented first-current entries of
[56, 58, 60, 61, 62 and 63](../../explore/circuit-general/twistor-completion/first/first.json).
Each entry has two rational channels, the constant and the
coefficient of $\zeta(3)$. Each graph has 99 spanning trees after
series compression. The [receipt](2026-12-13-twistor-first.jsonl)
contains channel checksums and the fresh modular values.

## Prefix numerators

The inputs shared with the computation are the original ordered edges
and sources, chain order, geometric exponent list and the seven
integer columns from the reconstructed archive. The replay verifies
its digests and height inequality. It tests these columns at three
fresh points per graph, one for each reconstruction prime.

At each point use a tensor product rule on the chain simplices. The
interval rule has three nodes and the two-dimensional rule has ten.
The code checks every degree through five, using homogeneity and
the unit sum of barycentric coordinates for the triangular rule.
This suffices since the [linear determinant](../../explore/nonSP/verify/k4_periods/README.md)
has degree at most four in any path, and one prefix fraction increases
this by at most one. There are $3^2 10^2=900$ nodes per point,
or 16,200 independent original grounded Laplacian solves.

At each node, for chain conductance $g_j$ and resistance fraction $w_e$,
the original edge conductance is $g_j/w_e$. With $U$ the tree-complement
sum and $Y$ the currents from the 11-dimensional grounded system,
form a matrix with first row all ones and the remaining rows the
five cycle rows multiplied edgewise by each of the three currents.
The cycle orientation is checked by adjoining incidence rows.
By the [density convention](../../code/htk/CONVENTIONS.md) multiply
its determinant by
$$
          U^5\frac{\prod_j g_j^4}{\sum_j g_j^{-1}}.
$$
This is the reciprocal numerator before simplex integration.
The six additional columns multiply it by a cumulative chain
fraction before integration. These checks sample reconstructed
polynomials. They do not constitute a second full reconstruction.

## Integer tree solves and two cuts

For each tree of the ten-edge core, retain every segment on its
tree chains. On each omitted chain delete one original segment.
The tree-complement sum selects this segment with probability its
resistance fraction, independently for different omitted chains.
If $F_i$ is the flow with the $i$th segment deleted and $P_i$
is the sum of fractions up to that segment, then on a path
with $l$ edges
$$
       \sum_{i=1}^l w_i F_i
         = F_l+\sum_{i=1}^{l-1}P_i(F_i-F_{i+1}).
$$
In this formula the flow is affine across all omitted chains
jointly. Indeed, on a broken chain the currents at both ends are
sums of source loads on the two sides of the break, while currents
on retained chains solve a fixed tree incidence system with these
loads added. The replay computes the constant by breaking every
omitted chain at its last segment, then obtains the differences
from integer solves on the original trees. This avoids the
production cycle-coordinate transfer.

A reciprocal exponent $a_j$ on a chain of length $l_j$ yields
resistance power $4-a_j+l_j$, increased by one for each omitted
chain. The denominator level is nine. The replay performs four
series and parallel beta integrations in a separate order, then
evaluates each distinct complete four-vertex graph by the
[two-loop kite recurrence](../../explore/nonSP/verify/k4_periods/core.py)
at two opposite cuts. For terminal powers $b_e$ the cut multiplier
is $\prod_e (b_e-1)!/8!$. Both channel sums agree exactly with
the angular calculation.

Run from this directory with the prefix archive produced by
[moments.py](../../explore/circuit-general/twistor-completion/first/moments.py).

~~~sh
python3 -B 2026-12-13-twistor-first.py "$archive" | cmp - 2026-12-13-twistor-first.jsonl
~~~
