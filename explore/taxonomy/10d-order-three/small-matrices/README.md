# Three- and four-dimensional defining representations

For the fundamental trace pairing on $\mathfrak{sl}_N$ the
[bare integrated ten-cochain](../ce/README.md) fails the classical
cocycle condition also at $N=3,4$. Use the eleven momenta in
[the two-dimensional calculation](../sl2/insertion.json), in exactly
the same order. With $E_{ij}$ the defining matrix units, let the first
three colours be $E_{12}+E_{21}$, the next three $E_{12}-E_{21}$ and
the remaining five $E_{11}-E_{22}$. These eleven colours lie in the
upper left two-dimensional block. Internal sums use the full algebra.

| $N$ | $Q_2 O_1$ | $Q_1 O_2$ | $Q_0 O_3$ |
|---:|---:|---:|---:|
| 2 | $118430229568/151875$ | $0$ | $-118430229568/151875$ |
| 3 | $1273404316213/1417500$ | $-3052093/6000$ | $-5090733036967/5670000$ |
| 4 | $1086401536709/1063125$ | $-121341319/81000$ | $-8678471455177/8505000$ |

The last column uses the [inhomogeneous Ward identity](../ce/README.md#the-inhomogeneous-ward-identity).
In both new cases the two nonclassical terms have unequal absolute
values. Together with the independent direct calculation for $N\ge5$
this proves nonclosure for every $\mathfrak{sl}_N$, $N\ge2$. The
statement concerns the original bare prescription, with lower-order
anomalies present.

## Inserting the hexagon into the theta graphs

Use the seventeen rooted theta graphs with the
[exact scalar expansions and moment controls](../sl2/README.md).
For an arbitrary matrix $A$, left and right multiplication commute,
so the adjoint trace is
$$
 \operatorname{Tr}_{\rm ad}((\operatorname{ad} A)^6)
 =\sum_{k=0}^6(-1)^k\binom6k
   \operatorname{tr}(A^k)\operatorname{tr}(A^{6-k}).
$$
The zeroth power has trace $N$. Extract the multilinear coefficient
in six separate letters by choosing which $k$ enter the first trace
and summing all orders in both traces. Divide by $2\cdot6!$ to get
the polarized colour of $O_1$. Contract cubics
$\operatorname{tr}(A[B,C])$ with dual pairs $E_{ij},E_{ji}$, including
at the root. The scalar centre gives zero at every cubic and in the
adjoint trace. The rooted stabilizer and spectator factorial are the
ones in the two-dimensional calculation.

Here is a separate normalization check. Denote the three displayed
colours in order by $X,Y,H$. The cyclic bracket basis is
$iX/2,Y/2,-iH/2$, with trace metric $-1/2$ times the identity.
The eleven external rescalings therefore give
$(-2i)^3 2^3(2i)^5=-2048$. The nine cubics and eleven inverse
metrics give another $(-1/2)^{-2}=4$. At $N=2$ each of the seventeen
contributions equals $-8192$ times its cyclic-basis value in
[the earlier receipt](../sl2/insertion.json).

## Inserting the theta graphs into the hexagon

The rooted hexagon has five ordinary vertices, with two spokes
connecting their ends to the insertion. Its colour contraction is
an ordered chain of five adjoint actions of the external colours.
The decomposition under the upper left $\mathfrak{sl}_2$ is
orthogonal between the following three sectors.

* On the centralizer the first adjoint action gives zero.
* On $\mathfrak{sl}_2$ both ends remain in this subalgebra. The
  eight-letter restriction of $O_2$ is an invariant alternating
  cochain of two determinants there, so it is identically zero by
  [the character calculation](../sl2/README.md#why-the-middle-term-vanishes).
  This applies to the restriction of any invariant eight-cochain
  of this weight, independently of the algebra used internally.
* For each $a=3,\ldots,N$ the four remaining letters
  $E_{1a},E_{2a},E_{a1},E_{a2}$ form a preserved space paired by
  transposition. Distinct $a$ are orthogonal and equivalent by
  permutations fixing the upper left block. Compute one such space,
  with both directions, and multiply by $N-2$.

For the last sector, alternate all $8!$ assignments on each of the
four theta graphs. The first two labels are the distinguished
spokes. Expand the two five-minors with voltage columns replaced by
their mean, as in the [two-loop formula](../../../twoloop-universal/twoloop.py).
The replacement works because
repeating the same path momentum in both voltage columns makes its
own path column a linear combination of those columns. Within
one path the quadratic term in the common fluctuation vanishes by
the same argument applied to the corresponding combination of path
columns. Fluctuations on distinct paths are independent.
Order all paths from the common initial vertex to the final vertex.
The product of the incidence orientation and tail-head Wick sign
is $-,+,-,+$ for lengths $(1,5,5),(2,4,5),(3,3,5),(3,4,4)$ in
order. Include the full unrooted automorphism divisor.

For the outer hexagon take edges in order
$5\to0\to1\to2\to3\to4\to5$, with root 5. The ordered kernel
is $-\det(p_0,\ldots,p_4)/120$. Its minus cancels the rooted
order-one minus. Removing heads before tails in reverse edge order
gives sign $-1$ with the root letters first spoke, second spoke,
then six spectators. The rooted stabilizer has order two.

On the uniform simplex of six edge fractions $x_0,\ldots,x_5$ the
first incoming current is
$\sum_{i=0}^4\sigma_i p_i$ with $\sigma_i=\sum_{k=i+1}^5 x_k$.
Indeed the consecutive forward currents differ by $p_i$ and their
weighted sum vanishes. The first spoke is oriented away from the
root, so its forward current enters with a minus. Eliminate the
second incoming current by conservation at the eight labels.
Each minor then uses the first current at most once. The only
required moments are
$$
 \mathbb E\sigma_i=\frac{5-i}{6},\qquad
 \mathbb E(\sigma_i\sigma_j)=
 \frac{(5-\max(i,j))(6-\min(i,j))}{42}.
$$
These follow by summing $(1+\delta_{kl})/42$ over the two tails.

Alternate the eleven labels and divide by $6!$ for the six
spectators of the polarized cochain. Sorting their colours saves
equivalent terms because simultaneous exchanges of the exterior
slots and the alternating cochain have sign $+1$. For spectator
multiplicities $m_i$ the sorted word thus has multiplicity
$6!/\prod_i m_i!$. For both insertions the final alternation
within the eleven colours uses the [ordered-minor algorithm](../ce/check_sl2.py).

## Replay and integer bounds

Run `python -B replay.py` with NumPy, NetworkX, SymPy and python-flint
to compare [all seventeen roots and both insertion sums](results.json).
No numerical estimate of a period enters.

All colour arrays have integer entries. Their contractions use
signed 64-bit modular arithmetic. The exact final colour lies
within the signed interval by the following bound. Every input
is a signed partial permutation matrix. Cut the two chords of a
theta graph, allowing at most $N^4$ assignments, and contract the
tree by expanding each commutator into two products. A trace of a
product of signed partial permutations is bounded by $N$. With
a hexagon insertion the bound is
$N^4 2^9 6! 2^6 N^2$, from the nine cubics and the polarized
adjoint trace. For the unrooted theta the bound is $N^4 2^{10}N$.
The open chain is bounded by $2^5 N$. All fit for $N\le4$.
The script checks bounds on the grouped integer sums before the
final arbitrary-precision rational calculation.
