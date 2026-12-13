# Every four-and-six cut with a simple cubic core

There are **112** original graphs whose ten-vertex cubic core is
simple and disconnects on two edges. All have finite geometric
polynomials at arbitrary balanced sources. The same three channels
$\pi^3,\pi^5,\pi^7$ suffice for any finite word of original currents.
The [new table](repeated.json) supplies 32 of the bare polynomials,
including two zero-colour checks. It uses the
[original channel and orientation convention](cuts.md).

To see completeness, the two edges leaving a component of a cubic
graph imply an even vertex count in that component. A two-vertex
side would have parallel edges. Thus every such cut splits four
vertices from six. Suppress the four original subdivisions and
test the 105 edge pairs on each distinct simple core in the
[census](../census/graphs_10.json). The [check](repeated.py)
finds the 11 [central-edge graphs](parallel.md), the 69
[distinct-path graphs](cuts.md), and the 32 cases below. The
four-vertex side always has five edges and is a diamond.

| Cubic core | Repeated marks | Original indices |
|---|---:|---|
| 48 | 9 | 429, 434, 439–443, 447, 452 |
| 55 | 19 | 2215–2220, 2224, 2229, 2234, 2239, 2244, 2249, 2254, 2258, 2263, 2268–2271 |
| 60 | 4 | 4094–4097 |

## The two tail columns

Keep the same [two-link chart](cuts.md#chart-and-sources).
For two marks on a directed path of total length $t$, the three
segments in order have lengths
$$
 t(1-r),\quad t(r-s),\quad ts,\qquad 0<s<r<1 .
$$
Order the two sources $p,p'$ by traversal and write $Y$ for the
incoming current on that path. The total voltage is
$t(Y+rp+sp')$. Thus all metric and voltage formulas still hold
with both marked indices equal. In particular each source uses the
same downstream endpoint in the tree-route prescription. If $C_i$
is the cycle row on that path, the two holomorphic tail columns
at fixed currents are $t p\otimes C_i$ and $t p'\otimes C_i$.
The common cycle row does not identify the two columns, since
their source factors are independent generically. Both angular
columns from metric differentiation are zero in these tail
directions. The absolute chart Jacobian is $t^2$.

This proves that the [local minor calculation](local.md#exterior-coefficient)
applies with identical marked indices in the last two columns.
Each denominator identity is checked by exact polynomial division.
The [global contraction](cuts.md#global-pfaffian) uses only the
dimensions of the two internal cycle spaces, the crossing
potentials, and the stated radial forms. These dimensions and
radial coordinates are unchanged. All signs are fixed by the
[original incidence formula](../k4/original.md) at three nonzero
points per graph. In particular when a path runs against its
original orientation the two source labels reverse and the new
fractions are $1-s,1-r$.

The only new left pair is $(0,0)$, already supported by the
[diamond moments](parallel.py). On the right the three extra
pairs have the following data. The indices are zero-based in the
[ordered templates](local.md#ordering-and-slots).

| Template and marked indices | Terms in $L$ | Terms in $Q$ | Distinct base powers | Minimum doubled convergence margin |
|---|---:|---:|---:|---:|
| h, 5 and 5 | 1,711 | 30 | 365 | 1 |
| h, 6 and 6 | 1,553 | 42 | 370 | 1 |
| k, 4 and 4 | 2,068 | 33 | 369 | 1 |

In all three cases the two denominators are $B^3,B^3$. The
[right-side integrator](sides.py) uses the unit square
$(r,x)$ with $s=rx$, including the Jacobian $r$. A term
$r^i s^j$ contributes
$$
 \frac1{(j+1)(i+j+2)} .
$$
Both powers of the total length from the subdivision Jacobian
increase the scalar index of the same edge. The three profiles
in the new table use 24,146 completed settings. These and all
the left settings pass the [same convergence tests](cuts.md#convergence-and-current-words).
For current words the extra segment proportions
$1-r,r-s,s$ are nonnegative and have polynomial moments on the
triangle. The counts of complementary tree edges on the two
sides are unchanged. This proves the extension to finite words.

## Signed physical contribution

The new table has 187 nonzero polynomial rows. The 768 original
assignments pass 2,064 signed automorphism comparisons. Graphs
447 and 2254 have all 24 original colour weights zero. They are
retained geometrically and were already absent in the sparse sum.
The other 30 graphs agree in all channels with the 126 removed
representatives carrying 274 rational coefficients. This sector
adds
$$
 -\frac{165153079661}{179094982282444800}
$$
to the coefficient of $N^6\pi^4$ in the normalization dividing by
$64\pi^3$ at geometric order six. The [receipt](repeated.json)
gives all four rank powers and cumulative channels. Including
the mixed cases, 37,126 representatives on 4,024 graphs remain.

Run after the [distinct-path replay](cuts.md#original-colour-and-replay)
from this directory.

~~~sh
python3 -B repeated.py /tmp/htf-two-link-pass.jsonl --emit /tmp/htf-repeated-pass.jsonl
~~~
