# Fourth-order ordered defining-line diagrams

Use the [ordinary crossing](../README.md) with both defining lines oriented and distinguished. At order $\hbar^4$ the following 57 ordered diagrams pass the exterior zeros. Their complete arbitrary-rank tensors are in [four_census.json](four_census.json). Separate [quantum derivative insertions](exchanges.md) act on lower orders.

| Cubic vertices | Wilson endpoints | Direct exchanges | Bulk shape | Ordered diagrams |
|---:|---:|---:|---|---:|
| 0 | 8 | 4 | none | 24 |
| 2 | 6 | 1 | single bulk edge | 18 |
| 3 | 5 | 0 | path, middle attached to first line | 6 |
| 3 | 5 | 0 | path, middle attached to second line | 6 |
| 4 | 4 | 0 | ring with adjacent attachments on each line | 2 |
| 4 | 4 | 0 | ring with alternating attachments | 1 |

## Completeness and ordering

Write $v,m,d$ for the three numerical columns. The edge count is $(3v+m)/2$, of which $d$ join the two lines directly. Subtraction of the vertex count gives $v+m=8$. Drop vacuum components, tadpoles, same-line exchanges, parallel internal edges and repeated attachments to one line at a single bulk vertex by the [regulated exterior identities](../individual-bulk/remaining_topologies.md).

Any induced graph on $u\ge2$ bulk vertices with $b$ edges uses $2b$ partial differential degrees on $3(u-1)$ relative coordinates. Every edge form annihilates the same generically nonzero weighted dilation vector. Therefore
$$
2b\le 3(u-1)-1.
$$
In particular, a bulk component needs $3u-2b\ge4$ Wilson attachments, and a lone vertex would require a repeated attachment. There is room for at most one component. This bounds $v\le4$, and every triangle is zero. With $v=2$ both vertices carry an attachment from each line and one direct exchange remains. With $v=3$ the endpoints of the path carry both lines and the middle vertex one. With $v=4$ the only connected triangle-free simple graph with four edges is the cycle. Its [full propagator product](ring.md) vanishes unless the lines have two attachments each.

Label all bulk vertices and all direct exchanges before taking endpoint orders. For $v=0,2,3,4$ the labeled counts are
$$
(4!)^2,\quad (3!)^2,\quad 3\cdot2\cdot 3!\,2!,\quad
3\binom42(2!)^2.
$$
Every ordered automorphism fixes all attachments and hence all vertices and direct exchanges. Dividing these counts by $v!\,d!$ gives $24,18,12,3$ with unit symmetry factor on each ordered representative. An alternating ring permits reversal of the second order while fixing both first endpoints by reflecting the **unlabeled** cycle. The adjacent case has two separate orders.

## Colors and exact replay

[The census](four_census.py) enumerates all simple graphs satisfying the inequalities on every induced subgraph and compares their canonical ordered classes with an explicit list. In the receipt, the two line lists specify generator multiplication order. Each vertex tuple $(a,b,c)$ means $\operatorname{tr}([T_a,T_b]T_c)$. Each integer labels one propagator, repeated at its two ends.

[The color calculation](four_colors.py) expands each commutator into its two cyclic words. For the trace pairing use the matrix units with reversed pairs on opposite ends of each edge. The central subtraction $-I\otimes I/N$ contributes only on direct exchanges because every vertex vanishes if any one argument is central. Each closed matrix loop contributes $N$. The two connections of the external indices give the full coefficients of exchange $P$ and identity $I$. An independent calculation in the census contracts integer tensors directly for $N=2,3,4$, clearing the direct-exchange denominators. It compares every entry in all 171 matrices.

Run from this directory with Python, NumPy and SymPy.

~~~sh
python3 four_census.py
python3 ring.py
~~~
