# The third obstruction on the three-dimensional simple algebra

For the [same three basis colours as the curvature calculation](../README.md), let the bracket be the cyclic antisymmetric tensor and the metric the identity. Use the integrated cochains in the [ten-dimensional Ward identity](../ce/README.md), omitting the common loop factor. Then on the eleven waves in [insertion.json](insertion.json),

$$
Q_0 O_3=-Q_2 O_1=\frac{1850472337}{19440000}.
$$

Thus the bare integrated third-order term fails the classical cocycle condition even for this algebra. The first-order anomaly remains present. The calculation does not assume that the third-order term is a class. The invariant cohomology of genuine cocycles in this degree and weight is computed [separately](cohomology/README.md).

## Why the middle term vanishes

At two loops an integrated term has eight slots and two five-by-five momentum determinants. Momentum conservation identifies the space of slot labels with the permutation representation on eight letters modulo the constant line. Call that seven-dimensional representation $V$. A pair of determinants comes from $(\bigwedge^5 V)^{\otimes 2}$. It suffices to count alternating invariant tensors even before imposing determinant identities.

For a permutation with cycle lengths $b_1,\ldots,b_s$, the trace on the single determinant factor is

$$
[t^5]\frac{\prod_j(1-(-t)^{b_j})}{1+t}.
$$

On the invariant colour sector the trace is

$$
([x^0]-[x^1])\prod_j(1+x^{b_j}+x^{-b_j}).
$$

Indeed the adjoint has weights $0,1,-1$ in root units. In every positive integral spin the zero and one weight spaces coincide in multiplicity, so subtraction selects precisely the trivial copies, including the action of the slot permutation. Multiply the colour trace by the squared determinant trace and $(-1)^{8-s}$. Summing over the 22 partitions with divisor $\prod_k k^{m_k}m_k!$, where $m_k$ counts parts equal to $k$, gives **zero**. This is the alternating multiplicity by character orthogonality. The [receipt](insertion.json) includes all summands. Consequently $O_2=0$ here. The incident currents and spectators still obey total momentum conservation at an insertion, so $Q_1 O_2=0$ as well.

## Two-loop insertion

The hexagon is one half of the symmetrized adjoint trace times the determinant of its first five momenta. Since $\operatorname{Tr}_{\rm ad}((\operatorname{ad} X)^6)=-2(X,X)^3$, its colour tensor is $-1/15$ times the sum over the fifteen pairings. The eleven external colours in order are $1,1,1,2,2,2,3,3,3,3,3$.

Root each of the four theta graphs of path lengths $(1,5,5),(2,4,5),(3,3,5),(3,4,4)$ at every vertex up to automorphism. There are seventeen rooted classes. Use vertex order with root last, cubic slots in incoming, output, outgoing order, and root slots in incident edge order followed by spectators. Remove both endpoints in reverse edge order, head first. Multiply by the sign orienting the cycle basis against the grounded incidence rows. Orienting paths from the common vertex $0$ toward vertex $9$ leaves some edges pointing away from the root. Their incoming momenta have the opposite sign. Reversing an edge changes the integral and the odd removal sign together.

Use the [two-loop chart](../../../twoloop-universal/twoloop.py) with path names $A,B,C$, lengths $n_P$, normalized path resistances $x^P_j$, and conductance fractions $w_P$. The sources at the eight interior vertices are $p_{P,k}$, and a root source is the sum of the spectator momenta. Put

$$
\sigma^P_k=\sum_{j>k}x^P_j,\qquad
L=p_0+\sum_{P,k}\sigma^P_k p_{P,k}.
$$

For an edge on path $P$ following $u$ interior vertices, the current is

$$
w_P L-\sum_k\sigma^P_k p_{P,k}+\sum_{k\le u}p_{P,k}.
$$

The two-loop determinant has columns $(L,0),(0,L)$ and then $(p_{A,k},0),(p_{B,k},p_{B,k}),(0,p_{C,k})$ in path order. Its scalar measure is the product of independent uniform path simplexes and a Dirichlet distribution of parameters $6-n_P$ on the conductances, times

$$
\frac{\prod_P (5-n_P)!}{6!\prod_P(n_P-1)!}.
$$

For two incident edges, replace the second column of the hexagon determinant by minus the final spectator, then move it to the end. This gives the first incoming current and all four spectator momenta with positive sign. For three incident edges do the same in the third column, giving the first two incoming currents and three spectator momenta with negative sign. Two copies of $L$ in this last determinant give zero. Only the means $\mathbb E w_P=(6-n_P)/7$ enter. In the bilinear expression one may replace both conductance fractions by their means because the entire quadratic part vanishes identically. The path fractions stay correlated across all three determinants. For decreasing cuts $k_1\ge\cdots\ge k_m$ in one path,

$$
\mathbb E\prod_{a=1}^m\sigma^P_{k_a}
=\prod_{a=1}^m\frac{n_P-k_a+a-1}{n_P+a-1}.
$$

This follows by expanding each tail sum from smallest support to largest. After each selected simplex coordinate, its Dirichlet parameter increases by one, and that coordinate belongs to every later support. The script compares this expansion against direct integration of the original five-column insertion for both the displayed and reversed momenta at **all seventeen roots**.

## Colour and alternation

Assign the three nonzero elements of the binary plane to the three colours. At each cubic the three incident elements sum to zero and their ordered orientation gives the sign. The first edges of paths $A,B$ are independent cycle choices, so the sixteen assignments, discarding zero legs, sum every internal colour. At the root each colour of even multiplicity $2a$ contributes $(2a)!/(2^a a!)$ pairings. Odd multiplicities give zero.

There are $11!/(3!3!5!)=9240$ external colour assignments, each with $3!3!5!=4320$ momentum permutations. To collect identical products of three minors, group slots by the subset of the three minors in which each occurs. Interchanging two slots within one subset of size $m$ contributes $(-1)^{1+m}$, including the exterior sign. The implementation retains this sign in sorting each group by colour and then evaluates the within-colour permutations. Divide by the rooted automorphism order and by the factorial of the number of spectators. The latter leaves every assignment of the incident currents once in the polarized hexagon. These terms sum to $1850472337/1296000$ for the unscaled sum of pairings. Multiplying by $-1/15$ and applying the Ward identity gives the claimed value.

Run `python3 insertion.py` with NetworkX, NumPy, SymPy and python-flint installed to compare the full result against the receipt.
