# Degree-ten cohomology for three momentum determinants

For the three-dimensional simple Lie algebra there is a second result independent of the Ward argument. Consider translation-invariant integrated local polynomial cochains on holomorphic ghosts. At each arity impose total momentum conservation, colour invariance and the transformation law of the third power of the determinant under linear changes of the five momentum coordinates. Alternate in the paired colour and momentum slots. All vector spaces are over characteristic zero. In this complex the dimensions and ranks are

| Arity | Cochain dimension | Rank to next arity |
|---:|---:|---:|
| 9 | 16 | 13 |
| 10 | 22 | 9 |
| 11 | 12 | |

Hence **degree-ten cohomology is zero**. Every classical cocycle in this sector admits a local invariant primitive. This statement applies only to cocycles. The [bare third-order term](../README.md) fails that hypothesis.

## Dimension

At arity $n$, let $V$ denote the permutation representation on the $n$ labels modulo the constant line. Taking this quotient in the linear momentum variables imposes exactly total momentum conservation. The Cauchy decomposition of degree-fifteen polynomials on the resulting $n-1$ five-vectors pairs equal partitions in the coordinate and label variables. The coordinate character $\det^3$ selects the single rectangle with five rows of length three. Thus the momentum space on labels has the Schur character for that rectangle, including all relations between the five-minors.

For a slot permutation of cycle lengths $b_1,\ldots,b_s$, set

$$
e_j=[t^j]\frac{\prod_{a=1}^s(1-(-t)^{b_a})}{1+t}.
$$

These are the exterior characters of $V$ by the eigenvalues of the cycles. The dual Jacobi–Trudi identity gives the momentum character
$\det(e_{5+j-i})_{i,j=1}^3$.
On the invariant colour sector the trace is
$([x^0]-[x^1])\prod_a (1+x^{b_a}+x^{-b_a})$,
by the positive integral spin cancellation described in the [two-loop computation](../README.md). Character orthogonality gives the dimension by multiplying these characters and summing with weight

$$
\frac{(-1)^{n-s}}{\prod_k k^{m_k}m_k!},
$$

where $m_k$ counts cycles of length $k$. The [replay](ranks.py) computes the three indicated dimensions directly.

## Rank witnesses

Each column is an explicit alternating cochain. A five-element list specifies the determinant of the five momenta in that order. Multiply the three listed determinants and the following colour factor, with slots numbered from zero.

* At arity nine use the three metric pairings of consecutive slots $0,1$ through $4,5$ and the invariant antisymmetric tensor on $6,7,8$.
* At arity ten use the five metric pairings of consecutive slots $0,1$ through $8,9$.

Sum over all slot permutations with exterior sign, with no factorial divisor. The rows evaluate their classical differential on the listed waves and the indicated ordered basis colours. For each pair $i<j$ put its Lie bracket and summed momentum first, retaining the remaining slots in order, with sign $(-1)^{i+j}$. The metric is the identity and the tensor at colours $0,1,2$ is $+1$. This differential preserves balanced momenta and determinant weight, and squares to zero by Jacobi.

[All input lists, integer matrices and determinants](witnesses.json) give a $13$-row minor of the first differential and a $9$-row minor of the second. Their determinants are respectively

$$
2069634610194431212164190642959511351695786687225919948268702269440,
\qquad
-1315279891626271977553386122420886700032000.
$$

The calculation sums 331,776 and 1,555,200 nonzero colour assignments per entry. For each bracket, the maximum absolute five-minor cubed times the number of surviving assignments bounds its contribution in absolute value. The sum of these bounds is checked below $2^{62}$ before using signed 64-bit arrays. All matrix determinants use arbitrary-precision integers. The sum of the two lower bounds on ranks equals the middle dimension, which proves exactness there without any assumption about the other arities.

Run `python3 ranks.py` with NumPy and python-flint. This calculation uses no Feynman integral inputs.

The [independent calculation](verify.md) repeats all 250 integer entries of the two minors by expanding the bracket directly in the original slots.
