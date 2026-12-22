# The two-vector kernel on nineteen gauge letters

In the [smaller colour model](../minimal/) with [metric multiples of the mixed tetrahedron removed](../first19/), write $e_{19}$ for evaluation in actual adjoint $E_8$ tensors at nineteen letters. Take integrated positive jets with $40+h$ derivatives at vector degree $h$. Then
$$
                       H^2(\ker e_{19},d_X)=0.
$$
Here the model is divided by the two indicated relation images. The [two-vector support](../two8.md) has 137 ordinary colour types. The [previous comparisons](../minimal/README.md#relation-quotients-and-remaining-tests) handle 36 of them. We prove injection on the remaining 101. Ordinary permutation splittings commute with substitution of the jet labels, transport and integration.

## Reduction of a relation

For free Lie $L$ write $M_\lambda=(S_\lambda L)_L$ and $C_r=M_{(r)}$. On these 101 types the third row is less than five. In particular there is no product starting with nineteen slots of type $(5,5,5)$ times two metrics. The relation of type $(12,6,1)$ is outside the tested types. The [first-bracket test](../first19/) removes the eighteen-slot part. The [joint orthogonal test](../spin19/) then subtracts the contributions of the seventeen-letter relation and chooses a lift of the double octic so that both the double octic and the mixed tetrahedron vanish. All remaining terms therefore sum to zero in the **formal** symmetric algebra of cyclic skew traces. Lie substitution preserves the cyclic degree of every trace factor.

Use descending total cyclic degree. A two-block in a signature means a formal metric with Lie words in its arguments. By the [single-trace coefficients](../../../../type-i/exceptional/fourth.md#restriction-to-sixteen-dimensional-rotations), a symmetric factor of degree $14,12,8$ is detected on its single block at its initial degree. Symmetrization before substitution gives exactly the corresponding $C_r$ there.

### Degree sixteen

Remove the fourteenth trace with a metric on $(14,2)$. For $M_{(10,4)}$ with a metric use $(10,4,2),(8,6,2)$ by the [tests through sixteen letters](../sixteen/README.md#products-and-two-row-projections) and [three brackets at seventeen](../seventeen/README.md#three-brackets-on-104). Retain the supplementary $(6,4,4)$ test with the external metric for the internal type $(10,4,1,1,1)$ of length seventeen.

Here $M_{(5,5,5)}$ with a metric cannot enter the first two tests for $M_{(10,4)}$. At fifteen initial letters a degree-fourteen projection has just one bracket. An eight-block or longer would leave at least seven symmetric singletons, exceeding five columns. On the supplementary test require length two on the metric and project the other seventeen inputs to the indicated internal type. The [character check](check.py) gives zero there for $M_{(5,5,5)}$. Thus the supplementary test is valid. Remove $M_{(5,5,5)}$ with a metric next, on $(6,4,4,2)$ by the [tests at fifteen and sixteen](../sixteen/README.md#the-new-three-rows) and at [seventeen](../seventeen/). This covers eight copies on five external types.

Now remove $C_{12}$ and $M_{(6,6)}$ with two metrics, on $(12,2,2)$ and $(6,6,2,2),(4,4,4,2,2)$ respectively. With metrics the two-row factor has length at most fifteen. The [two sixes and three fours](../sixpairs/) suffice, together with the [initial cases](../../../../type-i/exceptional/fourth.md). The high-factor tests use no metric block of their own, so the high-factor injection tensors with the symmetric algebra of independent metrics. At this and each subsequent degree finish with an octic times metrics and then pure metrics.

### Degrees fourteen and twelve

Take the single fourteenth trace and the bare $M_{(10,4)}$ on $(10,4),(8,6)$. For this last factor also use the [lower projection](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing) on $(10,2)$. Remove the single twelfth trace before that test. Neither can interfere with the other, since $C_{12}$ at fourteen has no $(10,4)$. A product of a metric with $M_{(6,6)}$ cannot enter the lower test, since $C_{10}$ at twelve has no $(6,6)$. These two zero multiplicities are [checked](check.py). A bare $M_{(6,6)}$ has no $(10,2)$ on its initial twelve inputs by the horizontal strip rule. Neither the single twelfth trace nor a ten-block at degree twelve can receive a contribution from $M_{(5,5,5)}$, since its initial fifteen letters leave only three excess letters. The cumulative ranks for $M_{(10,4)}$ on the three signatures are $8792,10120,10374$.

Remove the bare $M_{(5,5,5)}$ on $(6,4,4)$ by the four-bracket tests below. This precedes projections involving an internal metric. Next take $C_{12}$ and $M_{(6,6)}$ each with a metric, keeping the metric on $(12,2)$ and on $(6,6,2),(4,4,4,2)$. All necessary two-row lengths through seventeen are covered by [the earlier six-pair tests](../sixpairs/) and [five brackets at seventeen](../seventeen/README.md#five-brackets-on-66). At degree twelve the bare $M_{(6,6)}$ separates on the same two high signatures without a metric. The remaining lower degrees use only octic and metric products. This proves the injection.

## The new ranks

The [ordinary counts](check.py) use [injectivity of the diagonal actions](../action/). The [fixed ranks](replay.log) attain the following multiplicities modulo $1009$, giving characteristic-zero lower bounds.

| Source | Types | Copies | Signatures |
|---|---:|---:|---|
| $M_{(6,6)}$ | 101 | 50051 | $(6,6),(4,4,4)$ |
| $M_{(10,4)}$ | 100 | 10374 | $(10,4),(8,6),(10,2)$ |
| $M_{(5,5,5)}$ | 29 | 167 | $(6,4,4)$ |

Use the [factored Young alternation](../sixpairs/README.md#factoring-the-young-alternation) for both [sixes](sixes.txt) and [unequal pairs](pairs.txt). Each line gives the initial slot count, shape, multiplicity, two primary masks, then a grid width and two masks for each supplementary test, then the mask on the third matrix block, zero when absent. Bit $i-1$ allows label $i$. The primary grid width is the least integer whose square is at least the multiplicity plus eight. The matrix assignments are independent on the two blocks. A third block uses a fixed matrix assignment for the first supplementary test and [the one-bracket functional](../two18/README.md#replay) for the second when there are twelve slots. A zero grid width omits that supplementary test. The [program](cyclic.cpp) prints cumulative ranks. For the two sixes the primary test gives 48015, the three fours raise this to 49958, and the hook on one of the fours supplies the remaining 93. Each column specifies the lengths of right-nested Lie words, a slash and the permutation of positions from zero down consecutive Young columns in base 36.

Use six consecutive skew pairs at twelve slots. At fourteen use four such pairs followed by six additional entries of the first row. For $(8,6)$ move any two of those six to the second row. For $(10,2)$ leave any two second-row entries on the short trace. Denote the other two by $U,V$. In each of the ten original first-row slots $X_i$ in turn insert $[[X_i,U],V]$ and sum. This is the [twice differentiated conjugation identity](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing) up to a common sign. The transferred pair is symmetric by that identity, so its two entries may be sorted separately. Omit the same factor of two on all tests for any skew pair of singletons coming from the same Young column.

For [the three-row columns](three.txt) use the [marked singleton calculation](../triples/) with **four** successive merges. Each record gives the shape, multiplicity, a bit for one additional active entry in the first block and the columns. The three digits before the slash are $f_1,f_2,f_3$, now summing to five with $f_1\ge1$. As before the first block ends with three active entries or four when the bit is set. In the latter case retain all eight terms of the alternating triple against the extra symmetric entry. The factor $7/n$ for $n=3,4$ is common to the column. The [calculation](three.cpp) uses the same independently alternating column permutations and skew merged labels.

For the largest cyclic sums, the [program](cyclic.cpp) uses signed 64-bit accumulators. A single side has at most seventeen letters. After the side alternations the three-block sum is bounded by $5760\cdot3^{19}\cdot1008^2<2^{63}$. In the elimination fewer than 4100 contributions of size at most $1008^2$ accumulate before reduction, below $2^{32}$. Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17.
