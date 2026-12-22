# Two-row cyclic projections at twenty and twenty-one letters

For the free Lie algebra $L$ put $M_\lambda=(S_\lambda L)_L$ and $C_r=(\operatorname{Sym}^r L)_L$. We test the **bare** summands $M_{(6,6)}$ and $M_{(10,4)}$ on the [one-vector and scalar supports](../shear8.md) left by the [earlier comparisons](../minimal/), dropping the [five six-row exclusions](../sixshear/). The [character calculation](check.py) uses the [letter action](../action/) and [additional action tests](../colour21/). The last three columns give cumulative ranks on formal cyclic projections.

| Letters | Initial type | Types | Copies | First | Second | Lower |
|---:|---|---:|---:|---:|---:|---:|
|20|$(6,6)$|45|8482|8159|8480|8482|
|21|$(6,6)$|21|5635|5384|5622|5635|
|20|$(10,4)$|52|7074|6202|6786|7074|
|21|$(10,4)$|34|4518|3737|4349|4518|

For $M_{(6,6)}$ the signatures are $(6,6),(4,4,4)$ and the [lower $(6,4)$ projection](../lower66/). The last test is needed on precisely eight of the recorded types. For $M_{(10,4)}$ they are $(10,4),(8,6)$ and the [lower $(10,2)$ projection](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing). A block of cyclic degree two is a metric with arbitrary Lie words as its arguments. Consequently these ranks give injectivity on each bare summand once other contributions to its signatures have been removed.

Use the [nineteen-letter construction](../lower19/README.md#the-new-ranks). At twelve slots, take six oriented skew pairs. For the first test place one member of each pair in each block. For the second distribute exactly two pairs to each edge of a triangle and give the two endpoints of each pair to the corresponding blocks. For the lower test place one member of each pair in the six-block. Select two of the remaining partners $U,V$ and place the other four in the four-block. In the six-block sum over the six replacements
$$
                     X_i\longmapsto [[X_i,U],V].
$$
This is the [nonzero degree-ten projection](../lower66/README.md#cyclic-degrees). Symmetry in the two partners follows from Jacobi and the simultaneous adjoint relation on the six symmetric slots. At fourteen slots the first four pairs are skew, with six additional first-row entries. For the second test move two additional entries to the second row. For the lower test leave two partners in the two-block and apply the same double bracket to each of the ten long-row slots in turn. All assignments include their orientation signs.

The [records for twelve](sixes.txt) and [fourteen](pairs.txt) use the same format. Each starts with slot count, ordinary shape and multiplicity, then the two primary masks, the width and two masks of each supplementary grid, and the mask on the third matrix of the triangle. A zero width omits a grid. The primary width is the least integer whose square is at least the multiplicity plus eight. A bit at position $i-1$ enables row label $i$. The [program](cyclic.cpp) sums symmetrized traces on independent four-by-four matrix assignments. Each remaining token gives lengths of right-nested words, a slash and a permutation numbered from zero down consecutive Young columns, using base 36. The column alternations use the [factored shuffle](../sixpairs/README.md#factoring-the-young-alternation), omitting the same factor two on all signatures for a skew pair of singleton entries in the same column.

Each pivot modulo $1009$ proves a characteristic-zero lower bound. On the recorded shapes the product of column factorials is at most $120960$. Thus the largest absolute accumulation is bounded by
$$
             5760\cdot120960\cdot1008^2=707921864294400<2^{63}.
$$
Here $5760=2^6 6!/(2!)^3$ counts oriented triangle assignments. The elimination uses fewer than $4100$ contributions of size at most $1008^2$ before reduction, below $2^{32}$. Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17 to reproduce the [ranks](replay.log).
