# Cyclic projections on six ordinary colour types

Use the [formal cyclic projections](../h1/README.md#the-formal-cyclic-projections) on
$$
 (11,5,2),\ (9,6,3),\ (13,5,1),\ (12,6,1),\ (11,7,1),\ (10,6,3).
$$
Write $L$ for the free Lie algebra, $M_\lambda=(S_\lambda L)_L$ for the diagonal adjoint coinvariants and $D=(\operatorname{Sym}^2(\operatorname{Sym}^8 L))_L$. The following projections are injective on the listed types. For the first two sources they are also injective on every subshape obtained by deleting at least two boxes. This includes all possible internal types when one or more metric factors are present.

| Source | Cyclic degrees | Types | Independent copies |
|---|---|---:|---:|
| $M_{(6,6)}$ | $(6,6)$ and $(4,4,4)$ | 46 | 907 |
| $M_{(10,4)}$ | $(10,4)$ and $(8,6)$ | 35 | 325 |
| $D$ without external metrics | $(8,8)$ and $(10,6)$ | 5 | 47 |

For the first source the two sixes alone give $134$ of $136$ at $(9,6,3)$ and $337$ of $342$ at $(10,6,3)$ in the [fixed test](replay.log). Adding the three fours gives full rank on both. All other tests of this source use only the two sixes. For $D$ there is no copy of $(9,6,3)$.

The [character calculation](check.py) uses the [diagonal action bounds](../action/README.md) including [nineteen letters for the two sixes](../action/marked/README.md). For $D$ use $M_{(16-j,j)}$ at $j=0,2,4,6,8$, with the cyclic quotient for $j=0$. The test concerns the formal cyclic factors after the orthogonal relation has been removed. It does not by itself prove injectivity of restriction to orthogonal tensors.

## Columns and functionals

Use the [column file](columns.txt) and the [matrix calculation](cyclic.cpp). Each line gives the initial slot count, the ordinary letter shape in base 36, the required multiplicity and the indicated number of columns. Before a slash are the lengths of right-nested Lie words, including singletons. After the slash is a permutation of the positions numbered from zero down consecutive columns of the letter shape. Fill each column with its row numbers and alternate within each column to obtain an ordinary highest vector. In the twelve- and fourteen-slot cases alternate the first six or four consecutive pairs of words between the two symmetric rows, placing all additional words in the longer row. In the sixteen-slot case take two consecutive rows of eight, symmetrized under interchange.

For the three fours, move two entries from each six to a third block, summing over all choices. The resulting map on the two-row type is symmetric in the three blocks by the determinant calculation in the [one-vector test](../h1/README.md#the-formal-cyclic-projections). For $(8,6)$ move two entries from the ten to the four. For the octics let $t_{k,j}$ be the average symmetric trace on $k-j$ first-row and $j$ second-row inputs. Polarize the two rows separately in
$$
 32400\,t_{8,0}t_{8,8}+\frac{20160^2}{128}\,t_{8,4}^2,
 \qquad t_{10,5}t_{6,3}.
$$
The first product averages the two orders of its factors. The mixed square averages over $\binom84^2$ choices. In the second projection omit its common denominator.

Evaluate each block by the trace of the symmetrized product of the indicated Lie words in four-by-four matrices, using separate matrix assignments for separate blocks. Each such functional kills its block's adjoint relations by cyclicity. Using the sum of all orders in each block changes a projection by common factorials. Group equal words with binomial multiplicities. Two entries in the same alternating letter column already skew in a final bracket or singleton pair may be kept in order, suppressing a common factor of two. On the two sixes, simultaneous exchange of the rows also gives equal summands. None of the omitted factors vanishes modulo $1009$.

Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17. Each record after the counts gives the initial slot count, ordinary letter shape and multiplicity, followed by the successive cyclic signatures and cumulative ranks. Full column rank modulo $1009$ gives the required lower bound over the rationals.
