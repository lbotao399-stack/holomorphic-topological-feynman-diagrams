# Two-row tests through height eight at eighteen letters

Let $L$ be free Lie on ordinary letters and $M_\lambda=(S_\lambda L)_L$ its diagonal adjoint coinvariants. In the following ranges the [two sixes and three fours](../../../../type-i/exceptional/fifth.md#the-three-projections-of-the-two-row-tensor) separate all of $M_{(6,6)}$ of height at most eight. For $M_{(10,4)}$ at eighteen letters use the [two highest signatures and the lower test](../two18/README.md#lower-cyclic-degrees). The [multiplicities](check.py) follow from the [action calculation](../action/README.md). The last two columns count the records here after subtracting earlier eighteen-letter tests in [h1](../h1/), [cyclic19](../cyclic19/) and [two18](../two18/).

| Slots | Letters | Types | Copies | Recorded types | Recorded copies |
|---|---:|---:|---:|---:|---:|
| $(6,6)$ | 14 | 14 | 17 | 14 | 17 |
| $(6,6)$ | 15 | 50 | 122 | 50 | 122 |
| $(6,6)$ | 16 | 119 | 900 | 119 | 900 |
| $(6,6)$ | 18 | 260 | 43468 | 201 | 39329 |
| $(10,4)$ | 18 | 170 | 2468 | 96 | 1131 |

At fourteen through sixteen letters the six-pair tests use no metric block. Thus products with arbitrary additional metric blocks still separate, including the earlier [twelve- and thirteen-letter cases](../sixteen/README.md#products-and-two-row-projections). At eighteen letters the seven new types requiring $(10,2)$ after $(10,4),(8,6)$ are $(10,4,2,2),(10,3,3,2),(9,4,2,2,1),(9,3,3,3),(9,4,2,1,1,1),(9,4,1^5),(8,4,1^6)$. This lower test applies after removing the single twelfth trace, as in [h119](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing).

## Factoring the Young alternation

The [six-pair calculation](replay.cpp) takes twelve right-nested Lie words grouped in consecutive skew pairs. On $(6,6)$ assign each pair in either orientation to the two blocks. On $(4,4,4)$ distribute two pairs to each edge of the triangle of blocks, again with both orientations. Use a minus sign for reversed orientation. An edge whose endpoints are singleton entries in the same Young column gives equal signed contributions in its two orientations, by interchanging the two labels in the Young alternation. Omit its factor of two across **all** tests of that input. Two singleton entries from one column assigned to the same block give zero by symmetry.

For a fixed assignment, reorder the original positions of each Young column into block order, including sorting the word patterns in each block. Multiply by the sign of this permutation. Partition the labels of that column into subsets of the prescribed sizes for the blocks. Multiply by the sign of the shuffle taking the sorted labels into these sorted subsets. Alternate the labels in each subset independently. The two signs and these smaller alternations give the original alternating sum, since each permutation has a unique decomposition this way. Thus the evaluations on the first two blocks form an outer product, multiplied by the value on the third block when present.

On a matrix block sum all orders of the Lie words with the last fixed by cyclicity. A common block factor is immaterial. The one-bracket test on the third four-block takes $[i,j],k,1,1$ to the sign of the permutation $i,j,k$ of $1,2,3$, summed over the choice of the marked singleton $k$. In particular $k=1$ gives three choices. This is the same [hook functional](../two18/README.md#replay). The [receipt](replay.log) gives cumulative ranks. For example, on $(7,5,3,2,1)$ the ranks are $952,985,986$ and on $(6,5,3,2,1,1)$ they are $739,761,780$.

## Replay

Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17. The arithmetic is modulo $1009$. Every pivot gives a characteristic-zero lower bound. The [short test](short.txt) uses the [existing grid convention](../two18/README.md#replay) unchanged. The [six-pair records](columns.txt) omit the leading slot count. They give the shape, multiplicity, two primary masks, two supplementary grid widths, supplementary masks in third, first, second block order and the columns. The primary grid width is the least integer whose square is at least the multiplicity plus eight. Both supplementary grids use the last two masks. The third mask is used only for the third matrix block. Bit $i-1$ enables label $i$. The [column digits](../cyclic19/README.md#columns-and-functionals) list lengths and a zero-based permutation of the positions down successive Young columns.
