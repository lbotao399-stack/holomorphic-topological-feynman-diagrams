# Five and six substitutions on the three rows of length five

Use the [smaller exceptional model](../minimal/) and the [one-vector and scalar supports](../shear8.md). For free Lie $L$ the projection of $(S_{(5,5,5)}L)_L$ to the formal cyclic signature $(6,4,4)$ is injective on all the additional types in the last two kernel tests.

| Gauge letters | Additional types | Types with a nonzero source | Multiplicity | Rank modulo 1009 |
|---:|---:|---:|---:|---:|
|20|57|10|33|33|
|21|39|4|21|21|

The multiplicities use the [small action theorem](../action/) through twenty and the [direct action ranks](../colour21/) at twenty-one. The [character calculation](check.py) checks all the counts independently of the selected columns.

## Transposing the substitutions

Use the [marked singleton calculation](../triples/) on the fifteen initial entries. For $q$ letters choose $f_1\ge1$, $f_2\ge f_3\ge0$ with
$$
               f_1+f_2+f_3=q-14 .
$$
The three cyclic lengths are $6+f_1,4+f_2,4+f_3$. At $f_i=0$ all entries of the block are passive. Otherwise take the first $2+f_i$ entries in cyclic order, with one further entry allowed in the first block. Sum over the insertions of the other entries as commuting scalars. Alternate the labels down each Young column. The active three-cycles are alternating, so sorting labels shared with a single Young column omits a common factorial. At every step sum once over the oriented cyclic adjacencies, using a skew map on the merged pair. The sign of reversed order is the bracket sign. The final active lengths are three or four in the first block and two in each other active block. This takes $f_1-1+f_2+f_3=q-15$ merges. The final determinant and the four symmetric triples use the same polarity and the same marked-singleton identity as at [nineteen](../lower19/). The omitted factor $7/n$ for first active length $n=3,4$ is common to the column.

The [program](replay.cpp) shortens this calculation as follows. Original labels one through three evaluate to the corresponding coordinate vectors. Unmerged original labels above three evaluate to zero. Any nonzero end term consists of five alternating triples. Hence each of the first three labels can remain unmerged at most five times. At $d$ remaining steps, discard the term if the excess of any one label over its final bound exceeds $d$, or if the sum of the positive excesses exceeds $2d$. Indeed a skew merge never consumes two identical labels and consumes at most two original labels. This pruning thus discards only zero terms. Each merged label is a deterministic function of the step and unordered pair, with a separate sign on reversing the pair. No injectivity of that assignment is needed for a lower bound.

In the [records](columns.txt), the base-36 shape, multiplicity and bit for the extra first entry precede the columns. Each column gives the three digits $f_i$, a slash and a base-36 permutation of the zero-based positions down consecutive Young columns. The [ranks](replay.log) give characteristic-zero lower bounds on the formal cyclic projection. Passing from this single source to actual exceptional evaluation also requires removal of the other generators and orthogonal relations.

Run `bash replay.sh | cmp - replay.log` with Python 3 and a C++17 compiler.
