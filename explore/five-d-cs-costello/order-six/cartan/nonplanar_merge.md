# Both nonplanar marked cores in the sixth-order integral

The [marked part of the folded equation](fold.md#five-loops-with-a-distinguished-square-root)
has 149 placements in all. The [cube](cube_rank.md) has 17 of them
and the [planar core with triangles](triangle_merge.md) has 58.
The two nonplanar cores account for the remaining 74. They have no
sixth rank power, but do contribute to the lower two powers.

Use the following edge orders from zero.

| Core | Edges | Cotrees | Automorphisms |
|---:|---|---:|---:|
| 0 | $05,06,07,15,16,17,23,24,27,34,36,45$ | 363 | 12 |
| 2 | $05,06,07,14,16,17,23,25,27,34,36,45$ | 392 | 16 |

For each core write $U(T)$ for the sum of products of the lengths
in each cotree. The [integer streams](nonplanar_merge.py) give the
full pair of rank coefficients on this core by integrating
$$
 \frac{\pi}{14370048000\,U(T)^{15/2}}
     \sum_d\sqrt{T_d}\sum_k T^k(v_{d,k,2},v_{d,k,4})
$$
in the original positive projective measure. Leave the common
$1/(6\pi^3)$ outside as in the other two marked cores. Every $k$ has
total degree 25, with exponents at most five. Each binary row also
keeps a zero column for the sixth power.

## Recovery and checks

Use the [position and coefficient bound](cube_rank.md#one-extraction-per-placement)
on each placement. Neither the inverse singular value argument nor
the degree restrictions use planarity. The selected radial sections
have at most 672 determinant summands on core zero and 736 on core two.
The endpoint norm bounds remain one on entries and two on each
momentum column. Thus on both cores the integer position polynomial
coefficients are bounded in magnitude by
$$
     60^2\cdot13860\cdot392^5\cdot736\cdot3\cdot3^7.
$$
Twice this bound is less than $281474976710597\cdot281474976710591$,
so agreement of the two balanced integer streams proves recovery.
The [common script](cube_rank.py) checks the vanishing sixth flag
coefficient before interpolation, checks the strict boundary gaps,
and compares both unit and square lengths against direct integration
of the positions.

Map the distinguished edge to its smallest image $d$ and minimize
the packed exponent over all maps with this image. These permutations
preserve the integral and require no extra multiplicity. The termwise
integration used here follows from the strict gaps. Within either
core $45\cdot5^{11}\cdot2^{47}\cdot2^{16}<2^{127}$ bounds every
accumulated absolute integer sum. The code checks the final signed
64-bit ranges exactly.

## Five merged streams

The [receipt](nonplanar_merge.json) records the two negative and
two positive counts separately. The combined row count is 40,687,618.
Zero entries in either rank column can occur alongside a nonzero
coefficient in the other.

| Core | $d$ | Placements | Rows | Maximum determinant terms |
|---:|---:|---:|---:|---:|
| 0 | 0 | 14 | 7,905,175 | 544 |
| 0 | 6 | 10 | 5,087,884 | 672 |
| 0 | 8 | 5 | 2,427,986 | 384 |
| 2 | 0 | 29 | 16,941,505 | 736 |
| 2 | 2 | 16 | 8,325,068 | 680 |

With the [folded input](fold.md), run in this directory. The
following command reconstructs all placements, so choose an output
directory with space for the individual streams as well as the five
merged streams.

~~~sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 -B nonplanar_merge.py /tmp/fold.jsonl /tmp/nonplanar | cmp - nonplanar_merge.json
~~~

To process just one group, append e.g. **--only 0 6** to the Python
command and compare that entry alone. With the two-prime placement
streams already validated and available, **--cached** repeats the
checks on them and the merge. Each merged file is named
**np-core-d.zst** with decimal numbers substituted, and its SHA-256
is over the uncompressed stream of little-endian records
**<Qqqq**. See [the cube](cube_rank.md) for the four-bit encoding.
