# Independent first currents on a reflected and an ordinary pair of paths

[Replay](2026-12-14-z5-reflection.py) · [Receipt](2026-12-14-z5-reflection.json) · [Paired coefficient construction](../../explore/circuit-general/bulk3-angular/paired_basis.md)

For each graph I checked the fourteen free slots in the
original labels. Both direct terminal pairs are $10\to11$.
The fixed dipole contributes $3K/8$ on label 15 and the
incidence equations have rank 33. Including this identity,
the supplied original slots and the bare value gives rank
49, so the resulting system determines the full tensor.
The coefficient signs use rational Euler bounds.

| Graph | Proper connected cyclic induced sets | Original solves | Scalar terms | Plane terms | Rank | Positive | Negative |
|---|---:|---:|---:|---:|---:|---:|---:|
| 81 | 39 | 2600 | 2928625 | 195698 | 4 | 28 | 20 |
| 196 | 40 | 2600 | 4518143 | 315269 | 5 | 17 | 31 |

The [inverse-chart test](2026-12-13-z5-first.py) reconstructs
two evaluations from the original graph before any power
reduction. It integrates the removed chain shares and
parallel splits by exact polynomial cubature. I compared
them to direct summation of each scalar archive on the
corresponding eleven distances, dividing out the grounded
Kirchhoff determinant to power nine. Every monomial passed
strict convergence at every required face. Connected induced
sets suffice because adding an internal edge increases the
loop bound by nine but adds at most eight to the sum of
powers, and disconnected components add. A proper spanning
edge set can be completed to the full graph with the same
strict inequality.

For graph 81 I used the two three-link paths in the order
$(6,4,5,1,0)$ and $(3,9,7,8,10)$, leaving distance 2.
In each path, for each reversed interval of power $c$ at
current integer shift $j$, insert the poles
$j+c-8,\ldots,j$. Advance the shift by the sum of the
interval and companion powers minus nine. Compute the
Laurent principal parts of this rational function at every
pole. For two poles $p,r$ of orders $i,j$ the angular
sum requires the seventh derivative at fixed product of
the two roots with varied sum. I evaluated that derivative
by truncated rational Taylor arithmetic. In the notation
of [the paired basis](../../explore/circuit-general/bulk3-angular/paired_basis.md)
the reflected path uses
$$
 (x,y,L,V,F,G,K)\longmapsto(1-x,1-y,V,L,-F,g,k).
$$
The remaining distance contributes $(xy)^{-b}$ for its
power $b$. Keeping the root difference signed throughout
accounts for the reflected orientation. Both independent
formal specializations agree exactly with each stored
plane polynomial. On graph 196 both paths use the
ordinary order, tested by the earlier three-link routine.
I checked the [paired basis](../../explore/circuit-general/bulk3-angular/paired_basis.py)
as well. The even and odd parts in the root difference
satisfy the two-root power recurrence with product $A$
and sum $1+A-E$. Therefore reflection changes the sign
of the odd root difference and interchanges those two
distance coordinates. This agrees with the direct
specialization on the actual scalar rows.

Finally [the Euler test](2026-12-13-path-bare.py) reassembles
the integrated channels from every plane and compares them
with the proposed coefficients. It is separate from the two
finite evaluations of the angular rational functions.

Run from this directory with the parent of the original
`htf81` and `htf196` archives as the first argument.
The second command rechecks the archived input hashes and
tensor assembly against the independent per-slot receipts.

~~~sh
python3 -B 2026-12-14-z5-reflection.py "$archive" | cmp - 2026-12-14-z5-reflection.json
python3 -B 2026-12-14-z5-reflection.py "$archive" --reuse | cmp - 2026-12-14-z5-reflection.json
~~~
