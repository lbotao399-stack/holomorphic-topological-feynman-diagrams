# Review of the rank bounds and the fifth-order marked sum

The [all-order bounds and order-five reconstruction](../../explore/five-d-cs-costello/order-six/tensor/even.md) pass. I checked the color argument and used a separate permutation count, independent half-edge traces for 500 placements and direct evaluations on an interpolation grid. The [script](2026-12-13-tensor-odd.py) and [receipt](2026-12-13-tensor-odd.json) require only Python. The [sixth-order review](2026-12-13-tensor.md) covers the sharp rank at that order.

## Rank and regularity

Cut $r$ internal scalar terms in a graph of loop number $\ell$. Its thickening has Euler characteristic $1-\ell+r$ and at most $1+r$ components. Subtracting $t$ nonempty traces and $r$ inverse rank factors gives upper degree $\ell+1-t$ with that same parity. Including the vertex orders gives $n+1-t$ at formal order $n$. The cyclic matrix test isolates one trace and the division determining the next vertex is constant in rank.

In the identity elimination of the [constant-rank argument](../../explore/five-d-cs-costello/order-six/zero-rank/README.md), every external scalar subtraction and every identity ending externally requires an original anticommutator at that slot. Joining a pair of flags cannot remove an original commutator, which kills an identity on contact. For positive loops the slots are at distinct vertices, so $s+q\le k$ even on four copies of $J=E_{11}-I/N$. The net rank exponent $(k+m-s-q)/2$ is nonnegative. On two copies of $J$ and the two off-diagonal matrix units, equality leaves at least four commutators. The constant-rank test requires a separate diagonal exterior input for each, but only two are available.

For even orders, cancellation at powers $-3,-1$ on four copies of $J$ gives $a_0=0$ and $a_1=6a_2$ in the notation of the proof. The constant test on two copies gives $v_{i,0}+v_{i,1}=2a_2$. For odd orders direct traces on the same inputs give $(0,-1+2/N,-1+2/N)$ on $(K_1,K_2,K_3)$. Interchanging labels by $(02)(13)$ reverses the first and third words and fixes the second. The two constant tests thus separate the second and third linear coefficients. Relabeling kills all three.

## Independent count for every order

The determinant variables carry the exterior square of the three-dimensional standard representation of the four labels. At any permutation its determinant is one. For trace $j$ the generating function of traces on symmetric powers is $1/D_j(z)$, where $D_j(z)=1-jz+jz^2-z^3$. Here $z$ counts momentum degree. The following characters follow from rotating the permuted words back to label zero and recording any reversal.

| Cycle lengths | Number | Sign | Momentum trace | Matchings | Trace differences |
|---|---:|---:|---:|---:|---:|
| $1,1,1,1$ | 1 | 1 | 3 | 3 | 3 |
| $2,1,1$ | 6 | −1 | −1 | 1 | −1 |
| $2,2$ | 3 | 1 | −1 | 3 | −1 |
| $3,1$ | 8 | 1 | 0 | 0 | 0 |
| $4$ | 6 | −1 | 1 | 1 | 1 |

Taking the alternating multiplicity with either of the last two columns gives
$$
 \frac1{24}\left(\frac3{D_3}+\frac3{D_{-1}}-\frac6{D_1}\right)
 =\frac{z^2(1+z)}{(1-z^2)^2(1-z^4)}.
$$
The degree $2h$ and $2h+1$ coefficients both equal $\lfloor(h+1)^2/4\rfloor$. For the sum of matchings, use the constant character one. The even part of
$$
 \frac1{24}\left(\frac1{D_3}-\frac3{D_{-1}}+\frac8{D_0}-\frac6{D_1}\right)
$$
is $z^6/((1-z^2)(1-z^4)(1-z^6))$. Its coefficient at $2h$ is $\lfloor(h^2+3)/12\rfloor$. There are $2h-1$ available rank powers in the sum, $2h$ in the differences and $h$ for the odd words. This gives both claimed upper bounds. The script also checks all 24 permutations through $h=32$. This argument alone does not imply equality.

## Four-loop colors and the fifth-order equation

At one odd mark every cut hits a commutator because the graph has no self-loop. Starting with the 50 lists of chains I followed all faces for all $2^{10}$ choices of cyclic orders. A reversal contributes a minus at every vertex except the marked one. Changing the starting cyclic order only changes a common sign within a placement. Empty faces count the rank power, and singleton external words vanish by tracelessness. After removing the first-order coupling the exact support is

| Rank powers present | Placements |
|---|---:|
| None | 210 |
| 2 alone | 230 |
| 4 alone | 36 |
| 2 and 4 | 24 |

All surviving words are reversal-odd single traces. For the integrated formula I used the archived theta coefficients and the original solved couplings. I summed the 24 ordered trees for each degree split with permutation sign and evaluated all six cyclic words before pairing reversals. The two vertex orders have different parity, so the tree has zero scalar correction. The test uses $N=4,\ldots,8$, two formal values $0,1$ for $\pi^2$, and $x=1$ with $y,z\ge0$ integers satisfying $y+z\le5$. These nodes determine polynomials of rank degree at most four, linear in $\pi^2$ and homogeneous of momentum degree five. The proposed marked sum cancels the lower terms in all $5\cdot2\cdot21\cdot6=1260$ comparisons. The coefficient of word $0123$ at $(u,v,w)=(3,1,-1)$ also matches the original integrated value.

The result determines the full alternating sum using the local equation. The half-edge replay audits the individual colors. It does not separately integrate the 500 placements.

~~~sh
python -B 2026-12-13-tensor-odd.py | cmp - 2026-12-13-tensor-odd.json
~~~
